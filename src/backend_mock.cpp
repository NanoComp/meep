/* Copyright (C) 2005-2026 Massachusetts Institute of Technology
%
%  This program is free software; you can redistribute it and/or modify
%  it under the terms of the GNU General Public License as published by
%  the Free Software Foundation; either version 2, or (at your option)
%  any later version.
%
%  This program is distributed in the hope that it will be useful,
%  but WITHOUT ANY WARRANTY; without even the implied warranty of
%  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
%  GNU General Public License for more details.
%
%  You should have received a copy of the GNU General Public License
%  along with this program; if not, write to the Free Software Foundation,
%  Inc., 59 Temple Place - Suite 330, Boston, MA 02111-1307, USA.
*/

/* Reference backends that test the core's coherence bookkeeping without a GPU.

   "mock" takes its timesteps with the host code (fields::cpu_step), but between calls it keeps
   the true values of both scopes in a private copy -- its "device" -- and fills the host arrays
   with NaN, as if the data lived where the host cannot see it.  A reader that skips
   fields::host_read() then sees NaN, and a writer that skips fields::host_write() loses its
   write at the next step, so running the test suites with MEEP_BACKEND=mock checks that every
   host access is covered.  Results must be bitwise identical to running without a backend.

   "mock-probes" also implements gather() and advance_with_probes() from the device copy. */

#include <limits>
#include <map>
#include <string>
#include <vector>

#include <stdio.h>

#include "meep.hpp"
#include "meep/backend.hpp"

using namespace std;

namespace meep {

namespace {

class poison_mock_backend : public fields_backend {
public:
  explicit poison_mock_backend(bool probes) : probes(probes) {}

  const char *name() const { return probes ? "mock-probes" : "mock"; }

  void attach(fields &f) { (void)f; } // the core uploads both scopes before the first step

  int advance(fields &f, int n) {
    restore(f, BACKEND_ALL);
    for (int k = 0; k < n; k++)
      cpu_step(f);
    capture(f, BACKEND_ALL);
    poison(f, BACKEND_ALL);
    return n;
  }

  int advance_with_probes(fields &f, int n, const probe_plan &plan, int stride,
                          complex<double> *out) {
    if (!probes) return 0;
    restore(f, BACKEND_ALL);
    int sample = 0;
    for (int k = 0; k < n; k++) {
      cpu_step(f);
      if (f.t % stride == 0) {
        for (size_t p = 0; p < plan.size(); p++) {
          complex<double> value = 0.0;
          for (const probe_term &term : plan[p])
            value += term.w * (term.phase * host_value(f, term.chunk, term.c, term.idx));
          out[sample * plan.size() + p] = value;
        }
        sample++;
      }
    }
    capture(f, BACKEND_ALL);
    poison(f, BACKEND_ALL);
    return n;
  }

  void download(fields &f, int scope) { restore(f, scope); }

  void upload(fields &f, int scope) { capture(f, scope); }

  bool gather(const fields &f, int chunk, component c, size_t n, const ptrdiff_t *idx,
              complex<double> *out) {
    if (!probes) return false;
    const fields_chunk *fc = f.chunks[chunk];
    for (size_t j = 0; j < n; j++) {
      const vector<realnum> &re = device_array(fc->f[c][0]);
      out[j] = fc->f[c][1] ? complex<double>(re[idx[j]], device_array(fc->f[c][1])[idx[j]])
                           : complex<double>(re[idx[j]]);
    }
    return true;
  }

private:
  bool probes;
  map<const realnum *, vector<realnum> > device; // device copy, keyed by host array

  struct host_array {
    realnum *p;
    size_t n;
    string label; // for error messages
  };

  // the host arrays of a scope, each once (H and B, or E and D, may share an array)
  static vector<host_array> arrays(fields &f, int scope) {
    map<realnum *, host_array> found;
    for (int i = 0; i < f.num_chunks; i++) {
      fields_chunk *fc = f.chunks[i];
      if (!fc->is_mine()) continue;
      const size_t ntot = fc->gv.ntot();
      char label[64];
      if (scope & BACKEND_FIELDS) FOR_COMPONENTS(c) for (int cmp = 0; cmp < 2; cmp++) {
          realnum *a[5] = {fc->f[c][cmp], fc->f_u[c][cmp], fc->f_w[c][cmp], fc->f_cond[c][cmp],
                           fc->f_bfast[c][cmp]};
          const char *kind[5] = {"f", "f_u", "f_w", "f_cond", "f_bfast"};
          for (int k = 0; k < 5; k++)
            if (a[k] && !found.count(a[k])) {
              snprintf(label, sizeof(label), "chunk %d %s[%s][%d]", i, kind[k], component_name(c),
                       cmp);
              found[a[k]] = host_array{a[k], ntot, label};
            }
        }
      if (scope & BACKEND_DFT)
        for (dft_chunk *dc = fc->dft_chunks; dc; dc = dc->next_in_chunk)
          if (dc->dft && dc->N * dc->omega.size() > 0) {
            realnum *p = reinterpret_cast<realnum *>(dc->dft);
            snprintf(label, sizeof(label), "chunk %d dft[%s]", i, component_name(dc->c));
            found[p] = host_array{p, 2 * dc->N * dc->omega.size(), label};
          }
    }
    vector<host_array> result;
    for (auto &a : found)
      result.push_back(a.second);
    return result;
  }

  void capture(fields &f, int scope) {
    for (auto &a : arrays(f, scope))
      device[a.p].assign(a.p, a.p + a.n);
  }

  void restore(fields &f, int scope) {
    for (auto &a : arrays(f, scope)) {
      const vector<realnum> &d = device_array(a.p, a.label.c_str());
      if (d.size() != a.n)
        meep::abort("mock backend: %s changed size without an upload", a.label.c_str());
      std::copy(d.begin(), d.end(), a.p);
    }
  }

  void poison(fields &f, int scope) {
    for (auto &a : arrays(f, scope))
      std::fill(a.p, a.p + a.n, numeric_limits<realnum>::quiet_NaN());
  }

  const vector<realnum> &device_array(const realnum *host, const char *label = "an array") const {
    auto it = device.find(host);
    if (it == device.end())
      meep::abort("mock backend: %s was allocated on the host after the last upload", label);
    return it->second;
  }

  // the value fields_chunk::get_field returns, read from the (current) host arrays
  static complex<double> host_value(const fields &f, int chunk, component c, ptrdiff_t idx) {
    if (idx < 0) return 0.0;
    const fields_chunk *fc = f.chunks[chunk];
    return fc->f[c][1] ? complex<double>(fc->f[c][0][idx], fc->f[c][1][idx])
                       : complex<double>(fc->f[c][0][idx]);
  }
};

} // namespace

// registered by name in backend.cpp
fields_backend *make_mock_backend(const fields &f) {
  (void)f;
  return new poison_mock_backend(false);
}

fields_backend *make_mock_probes_backend(const fields &f) {
  (void)f;
  return new poison_mock_backend(true);
}

} // namespace meep
