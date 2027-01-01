#pragma once
// Bounded-RAM tabix/streaming htslib VCF/VCF.GZ lookup for --germline-vcf (INFO/AF) and --pon-vcf.
#include <htslib/hts.h>
#include <htslib/kstring.h>
#include <htslib/tbx.h>

#include <algorithm>
#include <cctype>
#include <cstdint>
#include <cstdlib>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace solvus {

inline void canonicalize_vcf_allele(int64_t& pos0, std::string& ref, std::string& alt) {
    while (ref.size() > 1 && alt.size() > 1 && ref.back() == alt.back()) {
        ref.pop_back();
        alt.pop_back();
    }
    while (ref.size() >= 2 && alt.size() >= 2 && ref.front() == alt.front()) {
        ref.erase(ref.begin());
        alt.erase(alt.begin());
        ++pos0;
    }
}

struct VcfPriorEntry {
    std::string chrom;
    int64_t pos0 = 0;
    std::string ref;
    std::string alt;
    float af = 1.0f;
    bool operator<(const VcfPriorEntry& o) const {
        return std::tie(chrom, pos0, ref, alt) < std::tie(o.chrom, o.pos0, o.ref, o.alt);
    }
};

struct VcfPriorTable {
    std::vector<VcfPriorEntry> germ;
    std::vector<VcfPriorEntry> pon;

    const VcfPriorEntry* find_germ(const std::string& ch, int64_t pos0, std::string_view r, std::string_view a) const {
        return find_in(germ, ch, pos0, r, a);
    }
    bool has_pon(const std::string& ch, int64_t pos0, std::string_view r, std::string_view a) const {
        return find_in(pon, ch, pos0, r, a) != nullptr;
    }

  private:
    static const VcfPriorEntry* find_in(const std::vector<VcfPriorEntry>& v, const std::string& ch, int64_t pos0,
                                        std::string_view r, std::string_view a) {
        if (v.empty()) return nullptr;
        VcfPriorEntry key{ch, pos0, std::string(r), std::string(a), 0.f};
        canonicalize_vcf_allele(key.pos0, key.ref, key.alt);
        auto it = std::lower_bound(v.begin(), v.end(), key);
        if (it != v.end() && it->chrom == key.chrom && it->pos0 == key.pos0 && it->ref == key.ref && it->alt == key.alt) return &(*it);
        return nullptr;
    }
};

namespace detail {

inline std::string vcf_upper(std::string_view s) {
    std::string r(s);
    for (char& c : r) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    return r;
}

inline bool vcf_parse_af_key(std::string_view info, std::string_view key, std::vector<float>& vals) {
    size_t pos = 0;
    while (pos < info.size()) {
        size_t end = info.find(';', pos);
        if (end == std::string_view::npos) end = info.size();
        const std::string_view tok = info.substr(pos, end - pos);
        if (tok.size() > key.size() + 1 && tok.compare(0, key.size(), key) == 0 && tok[key.size()] == '=') {
            const std::string_view vstr = tok.substr(key.size() + 1);
            size_t vp = 0, idx = 0;
            while (vp <= vstr.size()) {
                size_t ve = vstr.find(',', vp);
                if (ve == std::string_view::npos) ve = vstr.size();
                const std::string sub(vstr.substr(vp, ve - vp));
                char* ep = nullptr;
                const float fv = std::strtof(sub.c_str(), &ep);
                if (ep && ep != sub.c_str() && fv >= 0.f && fv <= 1.f) {
                    if (idx >= vals.size()) vals.resize(idx + 1, -1.f);
                    if (fv > vals[idx]) vals[idx] = fv;
                }
                ++idx;
                if (ve == vstr.size()) break;
                vp = ve + 1;
            }
            return true;
        }
        pos = end + 1;
    }
    return false;
}

// Frequency of each alternate allele as AC / AN, for lists that give counts instead
inline void vcf_af_from_counts(std::string_view info, std::vector<float>& vals) {
    const auto value = [&](std::string_view key) -> std::string {
        for (size_t pos = 0, end; pos < info.size(); pos = end + 1) {
            end = std::min(info.find(';', pos), info.size());
            const std::string_view tok = info.substr(pos, end - pos);
            if (tok.size() > key.size() && tok.starts_with(key)) return std::string(tok.substr(key.size()));
        }
        return {};
    };
    const double an = std::strtod(value("AN=").c_str(), nullptr);
    if (!(an > 0)) return;
    const std::string ac = value("AC=");
    size_t at = 0;
    for (const char* p = ac.c_str(); *p; ++p, ++at) {
        char* end = nullptr;
        const double count = std::strtod(p, &end);
        if (at >= vals.size()) vals.resize(at + 1, -1.f);
        if (end != p && count >= 0 && count <= an && vals[at] < 0.f) vals[at] = static_cast<float>(count / an);
        while (*end && *end != ',') ++end;
        if (!*end) break;
        p = end;
    }
}

inline void vcf_parse_line_into(
    std::string_view line,
    bool parse_af,
    float default_no_af,
    const std::vector<VcfPriorEntry>* filter_sorted,
    std::vector<float>& afs,
    std::vector<VcfPriorEntry>& out
) {
    if (line.empty() || line[0] == '#') return;
    size_t p[9];
    size_t cur = 0;
    int nf = 0;
    while (nf < 9 && cur <= line.size()) {
        size_t tb = line.find('\t', cur);
        if (tb == std::string_view::npos) tb = line.size();
        p[nf++] = cur;
        cur = tb + 1;
        if (tb == line.size()) break;
    }
    if (nf < 5) return;
    auto fld = [&](int i) -> std::string_view {
        const size_t a = p[i];
        const size_t b = (i + 1 < nf) ? (p[i + 1] - 1) : line.size();
        return line.substr(a, b - a);
    };
    const std::string ch(fld(0));
    char* ep = nullptr;
    const std::string pos_s(fld(1));
    const int64_t pos1 = std::strtoll(pos_s.c_str(), &ep, 10);
    if (!ep || ep == pos_s.c_str() || pos1 <= 0) return;
    const int64_t base_pos0 = pos1 - 1;
    const std::string ref_raw = vcf_upper(fld(3));
    const std::string_view alt_all = fld(4);
    afs.clear();
    if (parse_af && nf >= 8) {
        const std::string_view info = fld(7);
        vcf_parse_af_key(info, "AF", afs);
        vcf_parse_af_key(info, "AF_popmax", afs);
        vcf_parse_af_key(info, "POPMAX", afs);
        vcf_parse_af_key(info, "gnomAD_AF", afs);
        vcf_af_from_counts(info, afs);
    }
    size_t ap = 0, ai = 0;
    while (ap <= alt_all.size()) {
        size_t ae = alt_all.find(',', ap);
        if (ae == std::string_view::npos) ae = alt_all.size();
        std::string alt_s = vcf_upper(alt_all.substr(ap, ae - ap));
        if (!alt_s.empty() && alt_s != "*" && alt_s != ".") {
            int64_t p0 = base_pos0;
            std::string rs = ref_raw;
            canonicalize_vcf_allele(p0, rs, alt_s);
            if (rs != alt_s) {
                bool keep = true;
                if (filter_sorted != nullptr) {
                    VcfPriorEntry probe{ch, p0, rs, alt_s, 0.f};
                    auto it = std::lower_bound(filter_sorted->begin(), filter_sorted->end(), probe);
                    keep = (it != filter_sorted->end() && it->chrom == probe.chrom &&
                            it->pos0 == probe.pos0 && it->ref == probe.ref && it->alt == probe.alt);
                }
                if (keep) {
                    float fv = default_no_af;
                    if (parse_af && ai < afs.size() && afs[ai] >= 0.f) fv = afs[ai];
                    out.push_back({ch, p0, std::move(rs), std::move(alt_s), fv});
                }
            }
        }
        ++ai;
        if (ae == alt_all.size()) break;
        ap = ae + 1;
    }
}

inline void vcf_dedup_max_af(std::vector<VcfPriorEntry>& out) {
    std::sort(out.begin(), out.end());
    size_t w = 0;
    for (size_t i = 0; i < out.size(); ++i) {
        if (w > 0 && out[w - 1].chrom == out[i].chrom && out[w - 1].pos0 == out[i].pos0 &&
            out[w - 1].ref == out[i].ref && out[w - 1].alt == out[i].alt) {
            if (out[i].af > out[w - 1].af) out[w - 1].af = out[i].af;
        } else {
            if (w != i) out[w] = std::move(out[i]);
            ++w;
        }
    }
    out.resize(w);
}

}  // namespace detail

// Bounded-RAM query: returns ONLY entries matching `keys` (O(len(keys)) RAM even on 700M-variant gnomAD!).
// Uses htslib tabix random-access when `.tbi`/`.csi` exists, else single-pass streaming filtered by candidate positions.
inline void query_vcf_entries_for_keys(
    const std::string& path,
    std::vector<VcfPriorEntry> keys,
    bool parse_af,
    float default_no_af,
    std::vector<VcfPriorEntry>& out
) {
    out.clear();
    if (path.empty() || keys.empty()) return;
    for (auto& k : keys) {
        k.ref = detail::vcf_upper(k.ref);
        k.alt = detail::vcf_upper(k.alt);
        canonicalize_vcf_allele(k.pos0, k.ref, k.alt);
    }
    std::sort(keys.begin(), keys.end());
    keys.erase(std::unique(keys.begin(), keys.end(), [](const VcfPriorEntry& a, const VcfPriorEntry& b) {
        return a.chrom == b.chrom && a.pos0 == b.pos0 && a.ref == b.ref && a.alt == b.alt;
    }), keys.end());

    struct HtsCloser { void operator()(htsFile* f) const { if (f) hts_close(f); } };
    struct TbxCloser { void operator()(tbx_t* t) const { if (t) tbx_destroy(t); } };
    struct ItrCloser { void operator()(hts_itr_t* it) const { if (it) hts_itr_destroy(it); } };

    std::unique_ptr<htsFile, HtsCloser> fp(hts_open(path.c_str(), "r"));
    if (!fp) throw std::runtime_error("cannot open VCF " + path);
    kstring_t ks = {0, 0, nullptr};
    std::vector<float> afs;

    // Fast Path 1: indexed BGZF VCF (.tbi / .csi) -> random-access ONLY around candidate coordinates!
    std::unique_ptr<tbx_t, TbxCloser> tbx(tbx_index_load3(path.c_str(), nullptr, 0));
    if (tbx) {
        // Group sorted keys into compact merged query intervals (<= 512 bp gap merged; pad 64 bp left for left-aligned indels)
        size_t i = 0;
        while (i < keys.size()) {
            const std::string& ch = keys[i].chrom;
            const int tid = tbx_name2id(tbx.get(), ch.c_str());
            size_t j = i;
            while (j < keys.size() && keys[j].chrom == ch) ++j;
            if (tid >= 0) {
                size_t a = i;
                while (a < j) {
                    int64_t q0 = std::max<int64_t>(0, keys[a].pos0 - 64);
                    int64_t q1 = keys[a].pos0 + static_cast<int64_t>(std::max<size_t>(1, keys[a].ref.size())) + 64;
                    size_t b = a + 1;
                    while (b < j && keys[b].pos0 - 64 <= q1 + 512) {
                        const int64_t e = keys[b].pos0 + static_cast<int64_t>(std::max<size_t>(1, keys[b].ref.size())) + 64;
                        if (e > q1) q1 = e;
                        ++b;
                    }
                    std::unique_ptr<hts_itr_t, ItrCloser> itr(tbx_itr_queryi(tbx.get(), tid, q0, q1));
                    if (itr) {
                        int got;
                        while ((got = tbx_itr_next(fp.get(), tbx.get(), itr.get(), &ks)) >= 0) {
                            detail::vcf_parse_line_into(std::string_view(ks.s, ks.l), parse_af, default_no_af, &keys, afs, out);
                        }
                        if (got < -1) {
                            std::free(ks.s);
                            throw std::runtime_error("truncated or corrupt VCF " + path);
                        }
                    }
                    a = b;
                }
            }
            i = j;
        }
        std::free(ks.s);
        detail::vcf_dedup_max_af(out);
        return;
    }

    // Path 2: unindexed VCF/VCF.GZ -> single-pass bounded-RAM stream keeping ONLY matching candidate keys!
    std::unordered_map<std::string, std::pair<int64_t, int64_t>> spans;
    for (const auto& k : keys) {
        auto it = spans.find(k.chrom);
        const int64_t lo = std::max<int64_t>(0, k.pos0 - 64);
        const int64_t hi = k.pos0 + static_cast<int64_t>(std::max<size_t>(1, k.ref.size())) + 64;
        if (it == spans.end()) spans.emplace(k.chrom, std::make_pair(lo, hi));
        else { it->second.first = std::min(it->second.first, lo); it->second.second = std::max(it->second.second, hi); }
    }
    int got;
    while ((got = hts_getline(fp.get(), '\n', &ks)) >= 0) {
        const std::string_view line(ks.s, ks.l);
        if (line.empty() || line[0] == '#') continue;
        const size_t t0 = line.find('\t');
        if (t0 == std::string_view::npos) {
            std::free(ks.s);
            throw std::runtime_error("malformed or corrupt VCF " + path);
        }
        const std::string ch(line.substr(0, t0));
        auto sp = spans.find(ch);
        if (sp == spans.end()) continue;
        const size_t t1 = line.find('\t', t0 + 1);
        if (t1 == std::string_view::npos) continue;
        char* ep = nullptr;
        const std::string ps(line.substr(t0 + 1, t1 - (t0 + 1)));
        const int64_t p0 = std::strtoll(ps.c_str(), &ep, 10) - 1;
        if (!ep || ep == ps.c_str() || p0 < sp->second.first || p0 > sp->second.second) continue;
        detail::vcf_parse_line_into(line, parse_af, default_no_af, &keys, afs, out);
    }
    std::free(ks.s);
    if (got < -1) throw std::runtime_error("truncated or corrupt VCF " + path);
    detail::vcf_dedup_max_af(out);
}

}  // namespace solvus
