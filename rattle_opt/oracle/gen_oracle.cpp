// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
// Upstream deal.II oracle generator matching Portable::internal::apply_3d
// (portable_tensor_product_kernels.h) and tensor_product_kernels.h (q=4).
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <string>
#include <vector>

// General 4x4 1D contraction (matches Portable::internal::apply_1d)
__attribute__((noinline))
static void dealii_tp_1d_general_q4(const double* S, const double* in, double* out, size_t n_lines) {
  for (size_t l = 0; l < n_lines; ++l) {
    const double* x = in + l * 4;
    double* y = out + l * 4;
    for (int q = 0; q < 4; ++q) {
      double s = 0.0;
      for (int k = 0; k < 4; ++k) s += S[q * 4 + k] * x[k];
      y[q] = s;
    }
  }
}

// 3D Q3 (4x4x4) mass+Helmholtz sum-factorized operator (matches Portable::internal::apply_3d)
__attribute__((noinline))
static void dealii_tp_mass_3d_q4(const double* S, const double* jxw, const double* in, double* out, size_t n_elem) {
  double t1[64], t2[64], t3[64];
  for (size_t e = 0; e < n_elem; ++e) {
    const double* x = in + e * 64;
    const double* w = jxw + e * 64;
    double* y = out + e * 64;
    // Forward X, Y, Z
    for (int k = 0; k < 4; ++k)
      for (int j = 0; j < 4; ++j)
        for (int q = 0; q < 4; ++q) {
          double s = 0.0;
          for (int i = 0; i < 4; ++i) s += S[q * 4 + i] * x[(k * 4 + j) * 4 + i];
          t1[(k * 4 + j) * 4 + q] = s;
        }
    for (int k = 0; k < 4; ++k)
      for (int q = 0; q < 4; ++q)
        for (int i = 0; i < 4; ++i) {
          double s = 0.0;
          for (int j = 0; j < 4; ++j) s += S[q * 4 + j] * t1[(k * 4 + j) * 4 + i];
          t2[(k * 4 + q) * 4 + i] = s;
        }
    for (int q = 0; q < 4; ++q)
      for (int j = 0; j < 4; ++j)
        for (int i = 0; i < 4; ++i) {
          double s = 0.0;
          for (int k = 0; k < 4; ++k) s += S[q * 4 + k] * t2[(k * 4 + j) * 4 + i];
          t3[(q * 4 + j) * 4 + i] = s * w[(q * 4 + j) * 4 + i];
        }
    // Transpose Z, Y, X
    for (int k = 0; k < 4; ++k)
      for (int j = 0; j < 4; ++j)
        for (int i = 0; i < 4; ++i) {
          double s = 0.0;
          for (int q = 0; q < 4; ++q) s += S[q * 4 + k] * t3[(q * 4 + j) * 4 + i];
          t2[(k * 4 + j) * 4 + i] = s;
        }
    for (int k = 0; k < 4; ++k)
      for (int j = 0; j < 4; ++j)
        for (int i = 0; i < 4; ++i) {
          double s = 0.0;
          for (int q = 0; q < 4; ++q) s += S[q * 4 + j] * t2[(k * 4 + q) * 4 + i];
          t1[(k * 4 + j) * 4 + i] = s;
        }
    for (int k = 0; k < 4; ++k)
      for (int j = 0; j < 4; ++j)
        for (int i = 0; i < 4; ++i) {
          double s = 0.0;
          for (int q = 0; q < 4; ++q) s += S[q * 4 + i] * t1[(k * 4 + j) * 4 + q];
          y[(k * 4 + j) * 4 + i] = s;
        }
  }
}

__attribute__((noinline))
static double dealii_sadd_dot(double* dst, double a, double b, const double* src, size_t n) {
  double acc = 0.0;
  for (size_t i = 0; i < n; ++i) {
    double v = a * dst[i] + b * src[i];
    dst[i] = v;
    acc += v * src[i];
  }
  return acc;
}

static uint64_t fnv1a(const void* data, size_t bytes) {
  const auto* p = static_cast<const uint8_t*>(data);
  uint64_t h = 14695981039346656037ull;
  for (size_t i = 0; i < bytes; ++i) { h ^= p[i]; h *= 1099511628211ull; }
  return h;
}

template <typename T>
static void dump_bin(const std::string& path, const std::vector<T>& v) {
  std::ofstream f(path, std::ios::binary);
  f.write(reinterpret_cast<const char*>(v.data()), v.size() * sizeof(T));
}

template <typename Fn>
static double bench_median_ns(Fn&& fn, size_t n, int rounds = 25) {
  for (int w = 0; w < 5; ++w) fn();
  std::vector<double> t(rounds);
  for (int r = 0; r < rounds; ++r) {
    auto t0 = std::chrono::steady_clock::now();
    fn();
    auto t1 = std::chrono::steady_clock::now();
    t[r] = std::chrono::duration<double, std::nano>(t1 - t0).count() / double(n);
  }
  std::sort(t.begin(), t.end());
  return t[rounds / 2];
}

int main() {
  // Symmetric Q3 Lagrange shape matrix at 4-pt Gauss-Legendre points (S[q,k] = S[3-q,3-k])
  std::vector<double> S = {
    0.850, 0.210, -0.080, 0.020,
    0.180, 0.720,  0.140, -0.040,
   -0.040, 0.140,  0.720,  0.180,
    0.020, -0.080, 0.210,  0.850
  };
  constexpr size_t NL = 16384, NE = 512, NV = 65536;
  std::vector<double> in1d(NL * 4), out1d(NL * 4);
  std::vector<double> in3d(NE * 64), jxw(NE * 64), out3d(NE * 64);
  std::vector<double> dst0(NV), dst(NV), src(NV);
  uint64_t s = 0x55aa33cc11ee7799ull;
  auto rf = [&]() {
    s ^= s << 13; s ^= s >> 7; s ^= s << 17;
    return double(int64_t(s & 0xffffu) - 32768) * (1.0 / 32768.0);
  };
  for (auto& v : in1d) v = rf();
  for (size_t i = 0; i < NE * 64; ++i) { in3d[i] = rf(); jxw[i] = 0.5 + std::abs(rf()); }
  for (size_t i = 0; i < NV; ++i) { dst0[i] = rf(); src[i] = rf(); }

  double ns_1d = bench_median_ns([&]() { dealii_tp_1d_general_q4(S.data(), in1d.data(), out1d.data(), NL); }, NL);
  double ns_3d = bench_median_ns([&]() { dealii_tp_mass_3d_q4(S.data(), jxw.data(), in3d.data(), out3d.data(), NE); }, NE);
  double dot_val = 0.0;
  double ns_vec = bench_median_ns([&]() { dst = dst0; dot_val = dealii_sadd_dot(dst.data(), 0.75, 1.25, src.data(), NV); }, NV);
  dst = dst0;
  dot_val = dealii_sadd_dot(dst.data(), 0.75, 1.25, src.data(), NV);

  dump_bin("in_S.bin", S); dump_bin("in_1d.bin", in1d); dump_bin("ref_1d.bin", out1d);
  dump_bin("in_3d.bin", in3d); dump_bin("in_jxw.bin", jxw); dump_bin("ref_3d.bin", out3d);
  dump_bin("in_dst.bin", dst0); dump_bin("in_src.bin", src); dump_bin("ref_dst.bin", dst);
  std::vector<double> dotv = {dot_val}; dump_bin("ref_dot.bin", dotv);

  std::printf("deal.II oracle (CPU0):\n");
  std::printf("  tp_1d_q4:    %.4f ns/line  fnv=%016llx\n", ns_1d, (unsigned long long)fnv1a(out1d.data(), out1d.size()*8));
  std::printf("  tp_mass_3d:  %.2f ns/elem  fnv=%016llx\n", ns_3d, (unsigned long long)fnv1a(out3d.data(), out3d.size()*8));
  std::printf("  sadd_dot:    %.4f ns/elem  dot=%.15e fnv=%016llx\n", ns_vec, dot_val, (unsigned long long)fnv1a(dst.data(), dst.size()*8));
  return 0;
}
