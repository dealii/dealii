// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception
// Direct C++ FFI parity & pinned CPU-0 benchmark harness for libdealii_rattle.so

#include "dealii_rattle.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <limits>
#include <string>
#include <vector>

namespace {

constexpr double kSaddA = 0.75;
constexpr double kSaddB = 1.25;
constexpr int kWarmupRounds = 5;

template <typename T>
std::vector<T> load_bin(const std::string& path) {
  std::ifstream f(path, std::ios::binary | std::ios::ate);
  if (!f) {
    std::fprintf(stderr, "ERROR: failed to open %s\n", path.c_str());
    std::exit(1);
  }
  const size_t sz = static_cast<size_t>(f.tellg());
  if (sz % sizeof(T) != 0) {
    std::fprintf(stderr, "ERROR: unaligned byte size %zu in %s\n", sz, path.c_str());
    std::exit(1);
  }
  f.seekg(0);
  std::vector<T> v(sz / sizeof(T));
  if (!f.read(reinterpret_cast<char*>(v.data()), static_cast<std::streamsize>(sz))) {
    std::fprintf(stderr, "ERROR: failed to read %s\n", path.c_str());
    std::exit(1);
  }
  return v;
}

uint64_t fnv1a_bytes(const void* data, size_t nbytes) {
  const auto* p = static_cast<const uint8_t*>(data);
  uint64_t h = 14695981039346656037ULL;
  for (size_t i = 0; i < nbytes; ++i) {
    h ^= static_cast<uint64_t>(p[i]);
    h *= 1099511628211ULL;
  }
  return h;
}

uint64_t ulp_diff_f64(double a, double b) {
  if (std::isnan(a) && std::isnan(b)) return 0;
  if (std::isnan(a) || std::isnan(b)) return ~0ULL;
  uint64_t ua = 0, ub = 0;
  std::memcpy(&ua, &a, 8);
  std::memcpy(&ub, &b, 8);
  if ((ua & 0x7FFFFFFFFFFFFFFFULL) == 0 && (ub & 0x7FFFFFFFFFFFFFFFULL) == 0) {
    return (ua == ub) ? 0ULL : 1ULL;
  }
  auto to_ordered = [](uint64_t u) -> __int128 {
    constexpr uint64_t sign = 0x8000000000000000ULL;
    return (u & sign) ? -static_cast<__int128>(u & ~sign)
                      : static_cast<__int128>(u);
  };
  const __int128 d = to_ordered(ua) - to_ordered(ub);
  return static_cast<uint64_t>(d < 0 ? -d : d);
}

struct DiffStats {
  double max_abs = 0.0;
  double max_rel = 0.0;
  uint64_t max_ulp = 0;
};

DiffStats compare_vecs(const std::vector<double>& a, const std::vector<double>& b) {
  DiffStats s;
  if (a.size() != b.size()) {
    s.max_abs = std::numeric_limits<double>::infinity();
    s.max_rel = std::numeric_limits<double>::infinity();
    s.max_ulp = ~0ULL;
    return s;
  }
  for (size_t i = 0; i < a.size(); ++i) {
    const double d = std::abs(a[i] - b[i]);
    const double denom = std::max({1.0, std::abs(a[i]), std::abs(b[i])});
    s.max_abs = std::max(s.max_abs, d);
    s.max_rel = std::max(s.max_rel, d / denom);
    s.max_ulp = std::max(s.max_ulp, ulp_diff_f64(a[i], b[i]));
  }
  return s;
}

template <typename T>
inline void do_not_optimize(T const& val) {
  asm volatile("" : : "r,m"(val) : "memory");
}

inline void clobber_memory() {
  asm volatile("" : : : "memory");
}

template <typename Fn>
double bench_median_ns(Fn&& fn, int warmup, int rounds) {
  for (int i = 0; i < warmup; ++i) {
    fn();
    clobber_memory();
  }
  std::vector<double> t;
  t.reserve(static_cast<size_t>(rounds));
  for (int r = 0; r < rounds; ++r) {
    clobber_memory();
    const auto t0 = std::chrono::steady_clock::now();
    fn();
    const auto t1 = std::chrono::steady_clock::now();
    clobber_memory();
    t.push_back(std::chrono::duration<double, std::nano>(t1 - t0).count());
  }
  std::sort(t.begin(), t.end());
  return t[t.size() / 2];
}

template <typename Setup, typename Fn>
double bench_median_ns_with_setup(Setup&& setup, Fn&& fn, int warmup, int rounds) {
  for (int i = 0; i < warmup; ++i) {
    setup();
    fn();
    clobber_memory();
  }
  std::vector<double> t;
  t.reserve(static_cast<size_t>(rounds));
  for (int r = 0; r < rounds; ++r) {
    setup();
    clobber_memory();
    const auto t0 = std::chrono::steady_clock::now();
    fn();
    const auto t1 = std::chrono::steady_clock::now();
    clobber_memory();
    t.push_back(std::chrono::duration<double, std::nano>(t1 - t0).count());
  }
  std::sort(t.begin(), t.end());
  return t[t.size() / 2];
}

}  // namespace

int main(int argc, char** argv) {
  std::string oracle_dir = "oracle";
  int rounds = 25;
  for (int i = 1; i < argc; ++i) {
    if (std::strcmp(argv[i], "--oracle-dir") == 0 && i + 1 < argc) {
      oracle_dir = argv[++i];
    } else if (std::strcmp(argv[i], "--rounds") == 0 && i + 1 < argc) {
      rounds = std::max(1, std::atoi(argv[++i]));
    }
  }

  const auto S = load_bin<double>(oracle_dir + "/in_S.bin");
  const auto in1d = load_bin<double>(oracle_dir + "/in_1d.bin");
  const auto ref1d = load_bin<double>(oracle_dir + "/ref_1d.bin");
  const auto in3d = load_bin<double>(oracle_dir + "/in_3d.bin");
  const auto jxw = load_bin<double>(oracle_dir + "/in_jxw.bin");
  const auto ref3d = load_bin<double>(oracle_dir + "/ref_3d.bin");
  const auto dst0 = load_bin<double>(oracle_dir + "/in_dst.bin");
  const auto src = load_bin<double>(oracle_dir + "/in_src.bin");
  const auto ref_dst = load_bin<double>(oracle_dir + "/ref_dst.bin");
  const auto ref_dot_v = load_bin<double>(oracle_dir + "/ref_dot.bin");

  if (S.size() < 16 || in1d.size() % 4 != 0 || ref1d.size() != in1d.size() ||
      in3d.size() % 64 != 0 || jxw.size() != in3d.size() || ref3d.size() != in3d.size() ||
      dst0.size() != src.size() || ref_dst.size() != dst0.size() || ref_dot_v.size() != 1) {
    std::fprintf(stderr, "ERROR: unexpected deal.II oracle fixture dimensions\n");
    return 1;
  }

  const size_t n_lines = in1d.size() / 4;
  const size_t n_elem = in3d.size() / 64;
  const size_t n_vec = dst0.size();
  const double ref_dot = ref_dot_v[0];

  int fails = 0;
  auto check = [&](const char* name, bool ok) {
    std::printf("PARITY %-34s : %s\n", name, ok ? "PASS" : "FAIL");
    if (!ok) ++fails;
  };

  // 1. 1D Q4 tensor product (general & centrosymmetric even-odd)
  std::vector<double> out1d_base(in1d.size()), out1d_opt(in1d.size()), out1d_eo(in1d.size());
  dealii_rattle_tp_1d_q4_base(S.data(), S.size(), in1d.data(), in1d.size(),
                              out1d_base.data(), out1d_base.size(), n_lines);
  dealii_rattle_tp_1d_q4_opt(S.data(), S.size(), in1d.data(), in1d.size(),
                             out1d_opt.data(), out1d_opt.size(), n_lines);
  dealii_rattle_tp_1d_evenodd_q4_opt(S.data(), S.size(), in1d.data(), in1d.size(),
                                     out1d_eo.data(), out1d_eo.size(), n_lines);
  const DiffStats s1_bo = compare_vecs(out1d_base, out1d_opt);
  const DiffStats s1_br = compare_vecs(out1d_base, ref1d);
  const DiffStats s1_or = compare_vecs(out1d_opt, ref1d);
  const DiffStats s1_er = compare_vecs(out1d_eo, ref1d);
  std::printf("  tp_1d_q4   base vs opt : max_rel=%.3e max_ulp=%llu\n",
              s1_bo.max_rel, static_cast<unsigned long long>(s1_bo.max_ulp));
  std::printf("  tp_1d_q4   opt  vs ref : max_rel=%.3e max_ulp=%llu fnv=%016llx\n",
              s1_or.max_rel, static_cast<unsigned long long>(s1_or.max_ulp),
              static_cast<unsigned long long>(fnv1a_bytes(out1d_opt.data(), out1d_opt.size() * 8)));
  std::printf("  tp_1d_eo   opt  vs ref : max_abs=%.3e max_rel=%.3e max_ulp=%llu fnv=%016llx\n",
              s1_er.max_abs, s1_er.max_rel, static_cast<unsigned long long>(s1_er.max_ulp),
              static_cast<unsigned long long>(fnv1a_bytes(out1d_eo.data(), out1d_eo.size() * 8)));
  check("tp_1d_q4 base vs opt", s1_bo.max_ulp == 0);
  check("tp_1d_q4 base vs ref", s1_br.max_rel <= 1e-13);
  check("tp_1d_q4 opt  vs ref", s1_or.max_rel <= 1e-13);
  check("tp_1d_evenodd_q4 opt vs ref", s1_er.max_abs < 1e-14);

  // 2. 3D Q4 sum-factorized mass operator (general & centrosymmetric even-odd)
  std::vector<double> out3d_base(in3d.size()), out3d_opt(in3d.size()), out3d_eo(in3d.size());
  dealii_rattle_tp_mass_3d_q4_base(S.data(), S.size(), jxw.data(), jxw.size(),
                                   in3d.data(), in3d.size(),
                                   out3d_base.data(), out3d_base.size(), n_elem);
  dealii_rattle_tp_mass_3d_q4_opt(S.data(), S.size(), jxw.data(), jxw.size(),
                                  in3d.data(), in3d.size(),
                                  out3d_opt.data(), out3d_opt.size(), n_elem);
  dealii_rattle_tp_mass_3d_evenodd_q4_opt(S.data(), S.size(), jxw.data(), jxw.size(),
                                          in3d.data(), in3d.size(),
                                          out3d_eo.data(), out3d_eo.size(), n_elem);
  const DiffStats s3_bo = compare_vecs(out3d_base, out3d_opt);
  const DiffStats s3_br = compare_vecs(out3d_base, ref3d);
  const DiffStats s3_or = compare_vecs(out3d_opt, ref3d);
  const DiffStats s3_er = compare_vecs(out3d_eo, ref3d);
  std::printf("  tp_mass_3d base vs opt : max_rel=%.3e max_ulp=%llu\n",
              s3_bo.max_rel, static_cast<unsigned long long>(s3_bo.max_ulp));
  std::printf("  tp_mass_3d opt  vs ref : max_rel=%.3e max_ulp=%llu fnv=%016llx\n",
              s3_or.max_rel, static_cast<unsigned long long>(s3_or.max_ulp),
              static_cast<unsigned long long>(fnv1a_bytes(out3d_opt.data(), out3d_opt.size() * 8)));
  std::printf("  tp_m3d_eo  opt  vs ref : max_abs=%.3e max_rel=%.3e max_ulp=%llu fnv=%016llx\n",
              s3_er.max_abs, s3_er.max_rel, static_cast<unsigned long long>(s3_er.max_ulp),
              static_cast<unsigned long long>(fnv1a_bytes(out3d_eo.data(), out3d_eo.size() * 8)));
  check("tp_mass_3d_q4 base vs opt", s3_bo.max_ulp == 0);
  check("tp_mass_3d_q4 base vs ref", s3_br.max_rel <= 1e-13);
  check("tp_mass_3d_q4 opt  vs ref", s3_or.max_rel <= 1e-13);
  check("tp_mass_3d_evenodd_q4 opt vs ref", s3_er.max_abs < 1e-14);

  // 3. Fused sadd + dot
  std::vector<double> dst_base = dst0, dst_opt = dst0;
  const double dot_base = dealii_rattle_sadd_dot_f64_base(
      dst_base.data(), n_vec, kSaddA, kSaddB, src.data(), n_vec);
  const double dot_opt = dealii_rattle_sadd_dot_f64_opt(
      dst_opt.data(), n_vec, kSaddA, kSaddB, src.data(), n_vec);
  const DiffStats sd_bo = compare_vecs(dst_base, dst_opt);
  const DiffStats sd_br = compare_vecs(dst_base, ref_dst);
  const DiffStats sd_or = compare_vecs(dst_opt, ref_dst);
  const double dot_denom = std::max({1.0, std::abs(ref_dot)});
  const double dot_rel_b = std::abs(dot_base - ref_dot) / dot_denom;
  const double dot_rel_o = std::abs(dot_opt - ref_dot) / dot_denom;
  std::printf("  sadd_dot   opt  vs ref : dst_ulp=%llu dot=%.15g ref=%.15g (rel=%.3e)\n",
              static_cast<unsigned long long>(sd_or.max_ulp), dot_opt, ref_dot, dot_rel_o);
  check("sadd_dot dst base vs opt", sd_bo.max_ulp == 0);
  check("sadd_dot dst base vs ref", sd_br.max_ulp <= 1);
  check("sadd_dot dst opt  vs ref", sd_or.max_ulp <= 1);
  check("sadd_dot dot base vs ref", dot_rel_b <= 1e-12);
  check("sadd_dot dot opt  vs ref", dot_rel_o <= 1e-12);

  if (fails != 0) {
    std::fprintf(stderr, "FAILED %d parity checks!\n", fails);
    return 1;
  }

  // Pinned CPU-0 benchmarks (run via: taskset -c 0 ./test_rattle_ffi)
  std::printf("\n=== Rattle FFI Pinned Benchmarks (libdealii_rattle.so, rounds=%d) ===\n", rounds);
  auto report = [](const char* name, double ns_b, double ns_o, size_t units, const char* unit_lbl) {
    std::printf("  %-24s : base=%8.2f us (%7.3f ns/%s)  opt=%8.2f us (%7.3f ns/%s)  speedup=%5.2fx\n",
                name, ns_b / 1e3, ns_b / static_cast<double>(units), unit_lbl,
                ns_o / 1e3, ns_o / static_cast<double>(units), unit_lbl,
                ns_b / ns_o);
  };

  const double ns_1d_base = bench_median_ns(
      [&]() {
        dealii_rattle_tp_1d_q4_base(S.data(), S.size(), in1d.data(), in1d.size(),
                                    out1d_base.data(), out1d_base.size(), n_lines);
        do_not_optimize(out1d_base[0]);
      },
      kWarmupRounds, rounds);
  const double ns_1d_opt = bench_median_ns(
      [&]() {
        dealii_rattle_tp_1d_q4_opt(S.data(), S.size(), in1d.data(), in1d.size(),
                                   out1d_opt.data(), out1d_opt.size(), n_lines);
        do_not_optimize(out1d_opt[0]);
      },
      kWarmupRounds, rounds);
  const double ns_1d_eo = bench_median_ns(
      [&]() {
        dealii_rattle_tp_1d_evenodd_q4_opt(S.data(), S.size(), in1d.data(), in1d.size(),
                                           out1d_eo.data(), out1d_eo.size(), n_lines);
        do_not_optimize(out1d_eo[0]);
      },
      kWarmupRounds, rounds);
  report("tp_1d_q4", ns_1d_base, ns_1d_opt, n_lines, "line");
  report("tp_1d_evenodd_q4", ns_1d_base, ns_1d_eo, n_lines, "line");
  std::printf("  %-24s : gen_opt=%7.3f ns/line  eo_opt=%7.3f ns/line  eo_vs_gen=%5.2fx\n",
              "tp_1d_evenodd vs opt",
              ns_1d_opt / static_cast<double>(n_lines),
              ns_1d_eo / static_cast<double>(n_lines),
              ns_1d_opt / ns_1d_eo);

  const double ns_3d_base = bench_median_ns(
      [&]() {
        dealii_rattle_tp_mass_3d_q4_base(S.data(), S.size(), jxw.data(), jxw.size(),
                                         in3d.data(), in3d.size(),
                                         out3d_base.data(), out3d_base.size(), n_elem);
        do_not_optimize(out3d_base[0]);
      },
      kWarmupRounds, rounds);
  const double ns_3d_opt = bench_median_ns(
      [&]() {
        dealii_rattle_tp_mass_3d_q4_opt(S.data(), S.size(), jxw.data(), jxw.size(),
                                        in3d.data(), in3d.size(),
                                        out3d_opt.data(), out3d_opt.size(), n_elem);
        do_not_optimize(out3d_opt[0]);
      },
      kWarmupRounds, rounds);
  const double ns_3d_eo = bench_median_ns(
      [&]() {
        dealii_rattle_tp_mass_3d_evenodd_q4_opt(S.data(), S.size(), jxw.data(), jxw.size(),
                                                in3d.data(), in3d.size(),
                                                out3d_eo.data(), out3d_eo.size(), n_elem);
        do_not_optimize(out3d_eo[0]);
      },
      kWarmupRounds, rounds);
  report("tp_mass_3d_q4", ns_3d_base, ns_3d_opt, n_elem, "el");
  report("tp_mass_3d_evenodd_q4", ns_3d_base, ns_3d_eo, n_elem, "el");
  std::printf("  %-24s : gen_opt=%7.3f ns/el    eo_opt=%7.3f ns/el    eo_vs_gen=%5.2fx\n",
              "tp_m3d_evenodd vs opt",
              ns_3d_opt / static_cast<double>(n_elem),
              ns_3d_eo / static_cast<double>(n_elem),
              ns_3d_opt / ns_3d_eo);

  volatile double dot_sink = 0.0;
  report("sadd_dot_f64",
         bench_median_ns_with_setup(
             [&]() { std::memcpy(dst_base.data(), dst0.data(), n_vec * sizeof(double)); },
             [&]() {
               dot_sink = dealii_rattle_sadd_dot_f64_base(
                   dst_base.data(), n_vec, kSaddA, kSaddB, src.data(), n_vec);
               do_not_optimize(dst_base[0]);
             },
             kWarmupRounds, rounds),
         bench_median_ns_with_setup(
             [&]() { std::memcpy(dst_opt.data(), dst0.data(), n_vec * sizeof(double)); },
             [&]() {
               dot_sink = dealii_rattle_sadd_dot_f64_opt(
                   dst_opt.data(), n_vec, kSaddA, kSaddB, src.data(), n_vec);
               do_not_optimize(dst_opt[0]);
             },
             kWarmupRounds, rounds),
         n_vec, "e");
  (void)dot_sink;

  std::printf("ALL DEAL.II DIRECT RATTLE FFI PARITY CHECKS PASSED\n");
  return 0;
}
