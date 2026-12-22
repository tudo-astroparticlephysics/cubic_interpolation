#include "CubicInterpolation/BicubicSplines.h"
#include "CubicInterpolation/InterpolantBuilder.h"

#include <Eigen/Dense>
#include <boost/math/differentiation/finite_difference.hpp>
#include <boost/math/interpolators/cardinal_cubic_b_spline.hpp>
#include <boost/serialization/access.hpp>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <memory>
#include <mutex>
#include <new>
#include <type_traits>
#include <vector>

#include <chrono>
#include <iostream>

// Cell cache of BicubicSplines<double>::evaluate(): the cached evaluation must
// repeat the floating-point operations of the original Eigen expression in
// the same order. That order depends on Eigen's vector instructions, so the
// cache is compiled in only for configurations verified bit for bit (Eigen
// 3.4, default flags):
//  - aarch64 (NEON): 2-double packets, fused multiply-adds;
//  - x86_64 with SSE2 only: 2-double packets, separate multiply and add.
// Elsewhere (e.g. AVX or FMA on x86_64, other architectures or Eigen
// versions) evaluate() is unchanged.
#if defined(EIGEN_VECTORIZE) && EIGEN_WORLD_VERSION == 3 && EIGEN_MAJOR_VERSION == 4
#if defined(__aarch64__) && defined(EIGEN_VECTORIZE_NEON)
#define CUBIC_SPLINES_CELL_CACHE 1
#define CUBIC_SPLINES_MADD(a, b, c) std::fma(a, b, c)
#elif defined(__x86_64__) && defined(EIGEN_VECTORIZE_SSE2) &&                 \
    !defined(EIGEN_VECTORIZE_AVX) && !defined(__AVX__) && !defined(__FMA__)
#define CUBIC_SPLINES_CELL_CACHE 1
#define CUBIC_SPLINES_MADD(a, b, c) ((a) * (b) + (c))
#endif
#endif
#ifndef CUBIC_SPLINES_CELL_CACHE
#define CUBIC_SPLINES_CELL_CACHE 0
#define CUBIC_SPLINES_MADD(a, b, c) ((a) * (b) + (c))
#endif

namespace cubic_splines {
namespace detail {

template <typename T> auto calculate_node(T val, unsigned int n_max) {
  auto n = std::floor(val);
  if (n < 0)
    return 0u;
  if (static_cast<unsigned int>(n) > n_max - 2u)
    return n_max - 2u;
  return static_cast<unsigned int>(n);
}

template <typename T> auto exponent_vector(T x) {
  auto x_vec = ::Eigen::Matrix<T, 4, 1>(4);
  for (size_t i = 0; i < 4; ++i) {
    x_vec(i) = 1;
    for (size_t j = 1; j <= i; ++j)
      x_vec(i) *= x;
  }
  return x_vec;
}
} // namespace detail

namespace detail {}

template <typename T> struct BicubicSplines<T>::RuntimeData {
  using MatrixX = ::Eigen::Matrix<T, ::Eigen::Dynamic, ::Eigen::Dynamic>;
  using Matrix4 = ::Eigen::Matrix<T, 4, 4>;

  MatrixX y, dydx1, dydx2, d2ydx1dx2;
  Matrix4 m =
      (Matrix4() << 1, 0, -3, 2, 0, 0, 3, -2, 0, 1, -2, 1, 0, 0, -1, 1).finished();

  // m^T * temp * m of every cell (n0, n1), as in evaluate(); only with
  // CUBIC_SPLINES_CELL_CACHE, for double and square tables of at most
  // max_cells cells, nullptr otherwise. The cells are computed at the first
  // evaluation. The environment variable CUBIC_INTERPOLATION_NO_CELL_CACHE
  // switches the cache off (used by the tests to compare with the original).
  static constexpr size_t max_cells = size_t(1) << 20; // 128 MiB of cells
  struct CellCoef {
    std::once_flag once;
    std::vector<Matrix4, ::Eigen::aligned_allocator<Matrix4>> c;
    bool identical = false; // set by the self-check in cells()
  };
  std::shared_ptr<CellCoef> cell_coef;

  // c = m^T * (temp * m) with the arithmetic of evaluate(): temp * m is
  // assigned by Eigen, the coefficients of m^T * (temp * m) are reductions
  // over 2-double packets, (a0 b0 + a2 b2) + (a1 b1 + a3 b3)
  Matrix4 cell_matrix(unsigned int n0, unsigned int n1) const {
    auto temp = ::Eigen::Matrix<T, 4, 4>(4, 4);
    temp.template block<2, 2>(0, 0) = y.block(n0, n1, 2, 2);
    temp.template block<2, 2>(2, 0) = dydx1.block(n0, n1, 2, 2);
    temp.template block<2, 2>(0, 2) = dydx2.block(n0, n1, 2, 2);
    temp.template block<2, 2>(2, 2) = d2ydx1dx2.block(n0, n1, 2, 2);
    Matrix4 p = temp * m;
    Matrix4 c;
    for (int i = 0; i < 4; ++i)
      for (int k = 0; k < 4; ++k)
        c(i, k) = CUBIC_SPLINES_MADD(m(0, i), p(0, k), m(2, i) * p(2, k)) +
                  CUBIC_SPLINES_MADD(m(1, i), p(1, k), m(3, i) * p(3, k));
    return c;
  }

  void prepare_cell_coef() {
    cell_coef = nullptr;
    if (!CUBIC_SPLINES_CELL_CACHE || !std::is_same<T, double>::value ||
        y.rows() != y.cols() || y.rows() < 2)
      return;
    auto const n = static_cast<size_t>(y.rows()) - 1u;
    if (n * n > max_cells || std::getenv("CUBIC_INTERPOLATION_NO_CELL_CACHE"))
      return;
    cell_coef = std::make_shared<CellCoef>();
  }

  // original evaluation (Eigen expression)
  T evaluate_original(T x0, T x1, unsigned int n0, unsigned int n1) const {
    auto temp = ::Eigen::Matrix<T, 4, 4>(4, 4);
    temp.template block<2, 2>(0, 0) = y.block(n0, n1, 2, 2);
    temp.template block<2, 2>(2, 0) = dydx1.block(n0, n1, 2, 2);
    temp.template block<2, 2>(0, 2) = dydx2.block(n0, n1, 2, 2);
    temp.template block<2, 2>(2, 2) = d2ydx1dx2.block(n0, n1, 2, 2);
    auto v1 = detail::exponent_vector(x0 - n0);
    auto v2 = detail::exponent_vector(x1 - n1);
    return v1.dot((m.transpose() * (temp * m)) * v2);
  }

  // evaluation with the precomputed cell matrix c: (c * v2)(i) and the dot
  // product with v1 are reductions over 2-double packets as in Eigen
  static T evaluate_cell(Matrix4 const &c, T x0, T x1, unsigned int n0,
                         unsigned int n1) {
    auto v1 = detail::exponent_vector(x0 - n0);
    auto v2 = detail::exponent_vector(x1 - n1);
    T w[4];
    for (int i = 0; i < 4; ++i)
      w[i] = CUBIC_SPLINES_MADD(c(i, 0), v2(0), c(i, 2) * v2(2)) +
             CUBIC_SPLINES_MADD(c(i, 1), v2(1), c(i, 3) * v2(3));
    return CUBIC_SPLINES_MADD(v1(0), w[0], v1(2) * w[2]) +
           CUBIC_SPLINES_MADD(v1(1), w[1], v1(3) * w[3]);
  }

  // cell matrices, computed at the first call; nullptr if they cannot be
  // allocated or if the self-check finds a result that differs in any bit
  // from evaluate_original(): then the original is used. The self-check (a
  // few points per cell) is a safety net only: equality is established by
  // the compile-time selection above and by the tests.
  Matrix4 const *cells() const {
    std::call_once(cell_coef->once, [this]() {
      auto n = static_cast<unsigned int>(y.rows()) - 1u;
      try {
        cell_coef->c.resize(static_cast<size_t>(n) * n);
      } catch (std::bad_alloc const &) {
        cell_coef->identical = false;
        return;
      }
      T const frac[4][2] = {
          {T(0.37), T(0.61)}, {T(0), T(0.999)}, {T(0.999), T(0)}, {T(0.5), T(0.25)}};
      bool identical = true;
      for (auto n0 = 0u; n0 < n && identical; ++n0)
        for (auto n1 = 0u; n1 < n && identical; ++n1) {
          auto const &c = cell_coef->c[static_cast<size_t>(n0) * n + n1] =
              cell_matrix(n0, n1);
          for (auto const &f : frac) {
            T const x0 = n0 + f[0], x1 = n1 + f[1];
            T const a = evaluate_cell(c, x0, x1, n0, n1);
            T const b = evaluate_original(x0, x1, n0, n1);
            identical = identical && std::memcmp(&a, &b, sizeof(T)) == 0;
          }
        }
      cell_coef->identical = identical;
      if (!identical) {
        std::cerr << "cubic_splines::BicubicSplines: precomputed cells differ "
                     "from the original evaluation; using the original.\n";
        cell_coef->c.clear();
        cell_coef->c.shrink_to_fit();
      }
    });
    return cell_coef->identical ? cell_coef->c.data() : nullptr;
  }

  RuntimeData() = default;

  RuntimeData(size_t n1, size_t n2)
      : y(n1, n2), dydx1(n1, n2), dydx2(n1, n2), d2ydx1dx2(n1, n2){};

  template <typename T1>
  RuntimeData(T1 &&_y, T1 &&_dydx1, T1 &&_dydx2, T1 &&_d2ydx1dx2)
      : y(std::forward<T1>(_y)), dydx1(std::forward<T1>(_dydx1)),
        dydx2(std::forward<T1>(_dydx2)), d2ydx1dx2(std::forward<T1>(_d2ydx1dx2)){};

  template <typename T1> static ::std::vector<T> to_vector(T1 m) {
    return ::std::vector<T>(m.data(), m.data() + m.rows() * m.cols());
  }

  auto get_dimensions() const {
    return std::array<long int, 2>{static_cast<long int>(y.rows()),
                                   static_cast<long int>(y.cols())};
  }

  StorageData to_storage_data() const;
};

template <typename T> struct BicubicSplines<T>::StorageData {
  using MatrixX = ::Eigen::Matrix<T, ::Eigen::Dynamic, ::Eigen::Dynamic>;

  ::std::array<long int, 2> size;
  ::std::vector<T> y, dydx1, dydx2, d2ydx1dx2;

  friend class boost::serialization::access;
  template <class Archive> void serialize(Archive &ar, const unsigned int) {
    ar &size;
    ar &y;
    ar &dydx1;
    ar &dydx2;
    ar &d2ydx1dx2;
  }

  template <typename V> inline auto to_matrix(V v) const {
    return ::Eigen::Map<MatrixX>(v.data(), size[0], size[1]);
  }

public:
  StorageData() = default;

  template <typename T1>
  StorageData(std::array<long int, 2> _size, T1 &&_y, T1 &&_dydx1, T1 &&_dydx2,
              T1 &&_d2ydx1dx2)
      : size(std::move(_size)), y(std::forward<T1>(_y)), dydx1(std::forward<T1>(_dydx1)),
        dydx2(std::forward<T1>(_dydx2)), d2ydx1dx2(std::forward<T1>(_d2ydx1dx2)){};

  auto to_runtime_data() const {
    return RuntimeData(to_matrix(y), to_matrix(dydx1), to_matrix(dydx2),
                       to_matrix(d2ydx1dx2));
  }
};

template <typename T>
typename BicubicSplines<T>::StorageData
BicubicSplines<T>::RuntimeData::to_storage_data() const {
  return StorageData(get_dimensions(), to_vector(y), to_vector(dydx1), to_vector(dydx2),
                     to_vector(d2ydx1dx2));
}

template <typename T>
BicubicSplines<T>::BicubicSplines(BicubicSplines::RuntimeData _data)
    : data(::std::make_unique<BicubicSplines::RuntimeData>(_data)) {
  data->prepare_cell_coef();
}

template <typename T>
BicubicSplines<T>::BicubicSplines(Definition const &def, std::string path,
                                  std::string filename) {
  try {
    auto storage_data = load<BicubicSplines>(path, filename);
    *this = BicubicSplines(storage_data.to_runtime_data());
  } catch (std::system_error const &ex) {
    if (ex.code().value() != ENOENT)
      throw(ex);
    *this = BicubicSplines(def);
    save(data->to_storage_data(), path, filename);
  }
}

template <typename T>
std::tuple<T, T> BicubicSplines<T>::back_transform(Definition const &def,
                                                   unsigned long n1,
                                                   unsigned long n2) const {
  auto x1 = def.axis[0]->back_transform(n1);
  auto x2 = def.axis[1]->back_transform(n2);
  return std::make_tuple(x1, x2);
}

template <typename T>
template <typename T1>
std::array<T, 2>
BicubicSplines<T>::_prime(T1 func, std::array<std::unique_ptr<Axis<T>>, 2> const &axis,
                          unsigned int n1, unsigned int n2) {
  using boost::math::differentiation::finite_difference_derivative;
  auto f_x1 = [&func, ax = axis[0].get(), x2 = axis[1]->back_transform(n2)](T t1) {
    return func(ax->back_transform(t1), x2);
  };
  auto f_x2 = [&func, ax = axis[1].get(), x1 = axis[0]->back_transform(n1)](T t2) {
    return func(x1, ax->back_transform(t2));
  };
  auto dydx = std::array<T, 2>();
  dydx[0] = finite_difference_derivative(f_x1, static_cast<T>(n1));
  dydx[1] = finite_difference_derivative(f_x2, static_cast<T>(n2));
  return dydx;
}

/* template <typename T> */
/* template <typename T1> */
/* std::vector<std::tuple<unsigned int, T>> */
/* BicubicSplines<T>::_prime(std::vector<T> const &yi, T1 func, unsigned int n_max) { */
/*   auto spline = boost::math::interpolators::cardinal_cubic_b_spline<T>( */
/*       yi.data(), yi.size(), 0, 1, func(0u), func(n_max)); */
/*   auto diff = std::vector<std::tuple<unsigned int, T>>(); */
/*   for (auto i = 0u; i < n_max; ++i) */
/*     diff.emplace_back(i, spline.prime(i)); */
/*   return diff; */
/* } */

template <typename T>
template <typename T1>
T BicubicSplines<T>::_double_prime(Definition const &def, T1 func, unsigned int n1,
                                   unsigned int n2) {
  using boost::math::differentiation::finite_difference_derivative;
  auto f_x1 = [&func, ax = def.axis[0].get()](T t1, T t2) {
    return func(ax->back_transform(t1), t2);
  };
  auto dydx1 = [&f_x1, n1](T t2) {
    return finite_difference_derivative([&f_x1, t2](T t1) { return f_x1(t1, t2); },
                                        static_cast<T>(n1));
  };
  auto dydx1_x2 = [&dydx1, ax = def.axis[1].get()](T t2) {
    return dydx1(ax->back_transform(t2));
  };
  return finite_difference_derivative(dydx1_x2, static_cast<T>(n2));
}

template <typename T>
BicubicSplines<T>::BicubicSplines(Definition const &def)
    : data(std::make_shared<RuntimeData>(def.axis[0]->required_nodes(),
                                         def.axis[1]->required_nodes())) {
  using boost::math::differentiation::finite_difference_derivative;
  auto func = [&def](T x1, T x2) {
    if (def.f_trafo)
      return def.f_trafo->transform(def.f(x1, x2));
    return def.f(x1, x2);
  };

  for (auto n1 = 0u; n1 < data->y.rows(); ++n1) {
    for (auto n2 = 0u; n2 < data->y.cols(); ++n2) {
      auto x = back_transform(def, n1, n2);
      data->y(n1, n2) = func(std::get<0>(x), std::get<1>(x));
    }
  }

  auto n_rows = data->y.rows();
  auto n_cols = data->y.cols();
  if (def.approx_derivates) {
    for (auto n1 = 0u; n1 < n_cols; ++n1) {
      auto yi = RuntimeData::to_vector(data->y.col(n1));
      auto diff = [this, &def, &func, n1](unsigned int n) {
        return _prime(func, def.axis, n, n1)[0];
      };
      auto spline = boost::math::interpolators::cardinal_cubic_b_spline<T>(
          yi.data(), yi.size(), 0, 1, diff(0u), diff(n_rows - 1));
      for (auto row = 0; row < n_rows; ++row)
        data->dydx1(n1, row) = spline.prime(row);
    }
    data->dydx1.transposeInPlace();

    ::Eigen::Matrix<T, ::Eigen::Dynamic, ::Eigen::Dynamic> y_rowise = data->y;
    y_rowise.transposeInPlace();
    for (auto n2 = 0u; n2 < n_rows; ++n2) {
      auto yi = RuntimeData::to_vector(y_rowise.col(n2));
      auto diff = [this, &def, &func, n2](unsigned int n) {
        return _prime(func, def.axis, n2, n)[1];
      };
      auto spline = boost::math::interpolators::cardinal_cubic_b_spline<T>(
          yi.data(), yi.size(), 0, 1, diff(0u), diff(n_cols - 1));
      for (auto col = 0; col < n_cols; ++col)
        data->dydx2(col, n2) = spline.prime(col);
    }
    data->dydx2.transposeInPlace();
  } else {
    for (auto n1 = 0u; n1 < n_rows; ++n1) {
      for (auto n2 = 0u; n2 < n_cols; ++n2) {
        auto dydx = _prime(func, def.axis, n1, n2);
        data->dydx1(n1, n2) = dydx[0];
        data->dydx2(n1, n2) = dydx[1];
      }
    }
  }
  if (def.approx_derivates) {
    ::Eigen::Matrix<T, ::Eigen::Dynamic, ::Eigen::Dynamic> dydx1_rowise = data->dydx1;
    dydx1_rowise.transposeInPlace();
    for (auto n2 = 0u; n2 < n_rows; ++n2) {
      auto yi = RuntimeData::to_vector(dydx1_rowise.col(n2));
      auto diff = [this, &def, &func, n2](unsigned int n) {
        return _double_prime(def, func, n2, n);
      };
      auto spline = boost::math::interpolators::cardinal_cubic_b_spline<T>(
          yi.data(), yi.size(), 0, 1, diff(0u), diff(n_cols - 1));
      for (auto col = 0; col < n_cols; ++col)
        data->d2ydx1dx2(col, n2) = spline.prime(col);
    }
    data->d2ydx1dx2.transposeInPlace();
  } else {
    for (auto n1 = 0u; n1 < n_rows; ++n1) {
      for (auto n2 = 0u; n2 < n_cols; ++n2)
        data->d2ydx1dx2(n1, n2) = _double_prime(def, func, n1, n2);
    }
  }
  data->prepare_cell_coef();
}

template <typename T> T BicubicSplines<T>::evaluate(T x0, T x1) const {
  auto n0 = detail::calculate_node(x0, data->y.cols());
  auto n1 = detail::calculate_node(x1, data->y.rows());
  if (data->cell_coef) {
    if (auto const *c = data->cells())
      return RuntimeData::evaluate_cell(
          c[static_cast<size_t>(n0) * (data->y.rows() - 1) + n1], x0, x1, n0, n1);
  }
  return data->evaluate_original(x0, x1, n0, n1);
}

template <typename T> std::array<T, 2> BicubicSplines<T>::prime(T x0, T x1) const {
  using boost::math::differentiation::finite_difference_derivative;
  auto grad = std::array<T, 2>();
  grad[0] =
      finite_difference_derivative([this, x1](T x_0) { return evaluate(x_0, x1); }, x0);
  grad[1] =
      finite_difference_derivative([this, x0](T x_1) { return evaluate(x0, x_1); }, x1);
  return grad;
}

template <typename T> T BicubicSplines<T>::double_prime(T x0, T x1) const {
  using boost::math::differentiation::finite_difference_derivative;
  return finite_difference_derivative(
      [this, x1](T x_1) {
        return finite_difference_derivative(
            [this, x_1](T x_2) { return evaluate(x_1, x_2); }, x1);
      },
      x0);
}
} // namespace cubic_splines

template class cubic_splines::BicubicSplines<double>;
template class cubic_splines::BicubicSplines<float>;
