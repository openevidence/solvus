#pragma once
#include <cstddef>
#include <bit>
#include <stdexcept>
#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__)
#include <immintrin.h>
#endif
// Repeats inside a string, and how one string differs from another.
//
// Gaps are told apart by the sequence they fall into: a repeat loses and gains whole units far more often than any other
// place loses or gains bases. The strings that molecules show at one place are therefore compared by a path on which
// whole units of a repeat are taken or added at once and cheaply, and any other gap or changed base is dear.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <string>
#include <string_view>
#include <vector>

namespace solvus::gap {

// Runs of A or T, runs of C or G, repeats of AC, of the other pairs, of AT, of units of three to six bases, and whatever
// is no repeat
enum Kind : uint8_t { kRunAT, kRunGC, kPairAC, kPairOther, kPairAT, kLongUnit, kPlain, kKinds };
constexpr int kContexts = 2 * kKinds;  // a kind as either strand reads it: a run of A is a run of T on the other
constexpr int kCopies = 48;            // copies of the unit are told apart below this number
constexpr int kLeastCopies = 3, kLongestUnit = 6;

struct Repeat {
    int from = 0, to = 0, unit = 1;
    uint8_t kind = kPlain, copies = 1;
    uint8_t context[2] = {2 * kPlain, 2 * kPlain + 1};  // as read forward and backward
};

inline int base_number(char c) { return c == 'A' ? 0 : c == 'C' ? 1 : c == 'G' ? 2 : c == 'T' ? 3 : 4; }

inline Repeat describe(std::string_view s, int from, int to, int unit) {
    Repeat r;
    r.from = from;
    r.to = to;
    r.unit = unit;
    r.copies = static_cast<uint8_t>(std::min(kCopies - 1, (to - from) / unit));
    char a = s[static_cast<size_t>(from)], b = unit == 2 ? s[static_cast<size_t>(from) + 1] : a;
    if (a > b) std::swap(a, b);
    bool other = false;  // written as the strand on which the unit comes second in the alphabet
    if (unit == 1) {
        r.kind = a == 'A' || a == 'T' ? kRunAT : kRunGC;
        other = a == 'T' || a == 'G';
    } else if (unit == 2) {
        r.kind = a == 'A' && b == 'T' ? kPairAT : (a == 'A' && b == 'C') || (a == 'G' && b == 'T') ? kPairAC : kPairOther;
        other = b == 'T' && a != 'A';
    } else {
        r.kind = kLongUnit;
    }
    r.context[0] = static_cast<uint8_t>(2 * r.kind + other);
    r.context[1] = static_cast<uint8_t>(2 * r.kind + (r.kind == kPairAT ? other : !other));
    return r;
}

// All stretches of three or more copies of a unit of one to six bases, as long as they go, each at its shortest unit
inline std::vector<Repeat> repeats_of(std::string_view s) {
    std::vector<Repeat> out;
    const int n = static_cast<int>(s.size());
    const auto same = [&](int i, int j) { return s[static_cast<size_t>(i)] == s[static_cast<size_t>(j)]; };
    for (int unit = 1; unit <= kLongestUnit; ++unit) {
        for (int i = 0; i + unit < n;) {
            if (!same(i, i + unit)) {
                ++i;
                continue;
            }
            int j = i;
            while (j + unit < n && same(j, j + unit)) ++j;
            const int from = i, to = j + unit;
            i = j + 1;
            if ((to - from) / unit < kLeastCopies) continue;
            bool shortest = true;
            for (int v = 1; v < unit && shortest; ++v) {
                if (unit % v) continue;
                bool all = true;
                for (int x = from; x + v < to && all; ++x) all = same(x, x + v);
                shortest = !all;
            }
            if (shortest) out.push_back(describe(s, from, to, unit));
        }
    }
    return out;
}

struct Text {  // a string with its repeats
    std::string s;
    std::vector<Repeat> repeats;
    int plain = 0;  // bases that are in no repeat
    Text() = default;
    explicit Text(std::string of) : s(std::move(of)), repeats(repeats_of(s)) {
        std::vector<char> in(s.size(), 0);
        for (const Repeat& r : repeats) std::fill(in.begin() + r.from, in.begin() + r.to, 1);
        plain = static_cast<int>(std::count(in.begin(), in.end(), 0));
    }
    int size() const { return static_cast<int>(s.size()); }
    int slots() const { return std::max(1, plain); }  // outside of repeats, where a gap can arise
};

constexpr int kMostChanges = 16;
struct Change {
    int16_t repeat = -1;  // number of the repeat of the first string of which it takes or adds whole units, -1: of none
    int16_t at = 0;       // where in the first string
    int16_t size = 0;     // bases added, taken away if negative; 0: another base
    int16_t shown = 0;    // where in the second string
};
struct Difference {
    int8_t n = 0;        // changes, -1: more than are told apart
    uint8_t events = 0;  // how many there are, also then
    float spread = 0;    // sum of the logarithms of the sizes of the gaps
    std::array<Change, kMostChanges> change{};
};

class Comparer {
  public:
    // what turns string a into string b. other: what it costs to take each base of b for a changed one, in 64ths of a
    // point; none: 16 points
    Difference operator()(const Text& a, std::string_view b, const int* other = nullptr) {
        other_ = other;
        const int la = a.size(), lb = static_cast<int>(b.size());
        int p = 0, q = 0;
        while (p < la && p < lb && a.s[static_cast<size_t>(p)] == b[static_cast<size_t>(p)]) ++p;
        while (q < la - p && q < lb - p && a.s[static_cast<size_t>(la - 1 - q)] == b[static_cast<size_t>(lb - 1 - q)]) ++q;
        const int m = la - p - q, n = lb - p - q;
        seen_.clear();
        if (!m && !n) return {};
        if (!n) {
            tell_gap(a, p, p, true, a.s.substr(static_cast<size_t>(p), static_cast<size_t>(m)));
        } else if (!m) {
            tell_gap(a, p, p, false, std::string(b.substr(static_cast<size_t>(p), static_cast<size_t>(n))));
        } else if (m == 1 && n == 1) {
            seen_.push_back({-1, static_cast<int16_t>(p), 0, static_cast<int16_t>(p)});
        } else {
#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__)
            if (available()) {
                transfer(a, b, p, m, n);
            } else
#endif
            {
                find_path(a, b, p, m, n);
            }
        }
        return summary();
    }

  private:
    // costs in 64ths: another base 16; whole units of a repeat 8 and 1 for each; any other gap 22 and 3 for each base.
    // one changed base is preferred to two gaps in repeats, those to two changed bases, and these to a gap inside a repeat
    // and one outside
    static constexpr int kPart = 64, kOtherBase = 16 * kPart, kUnits = 8 * kPart, kUnit = kPart, kGap = 22 * kPart, kGapBase = 3 * kPart;
    const int* other_ = nullptr;
    static constexpr int kNever = 1 << 28;
    static constexpr int kBand = 64;  // bases by which the path may stray from the straight way between the ends

    struct Near {  // a repeat that reaches into the stretch that is compared
        int number, from, to, unit, open;
        size_t at, fits;
    };
    struct Whole {  // best ways to a place by taking or adding whole units of a repeat, and by how many
        int less, more;
        uint16_t taken, added;
    };
    std::vector<Change> seen_;
    std::vector<int> best_, less_, more_;
    std::vector<uint32_t> way_;
    std::vector<uint8_t> goes_on_;
    std::vector<Near> near_;
    std::vector<Whole> whole_;
    std::vector<char> fits_;
#if defined(__x86_64__) && defined(__GNUC__) && !defined(__clang__)
    static bool available(){static const bool x=__builtin_cpu_supports("avx512f"); return x;}
    static constexpr int lanes=16, periods=kLongestUnit, incident=2*periods;
    static_assert(periods<=6&&lanes>periods&&lanes==16);
    using Mask=uint16_t;
    using V=__m512i;
    static __attribute__((target("avx512f"))) V fetch(const int* a){return _mm512_loadu_si512(a);}
    static __attribute__((target("avx512f"))) V fill(int x){return _mm512_set1_epi32(x);}
    static __attribute__((target("avx512f"))) int at(V a,int i){int parts[lanes];_mm512_storeu_si512(parts,a);return parts[i];}
    static __attribute__((target("avx512f"))) V plus(V a,V b){return _mm512_add_epi32(a,b);}
    static __attribute__((target("avx512f"))) V both(V a,V b){return _mm512_and_si512(a,b);}
    static __attribute__((target("avx512f"))) V take(Mask m,V a,V b){return _mm512_mask_blend_epi32(m,b,a);}
    static __attribute__((target("avx512f"))) Mask eq(V a,V b){return _mm512_cmpeq_epi32_mask(a,b);}
    static __attribute__((target("avx512f"))) Mask lt(V a,V b){return _mm512_cmplt_epi32_mask(a,b);}
    static __attribute__((target("avx512f"))) V smaller(V a,V b){return _mm512_maskz_min_epi32(65535,a,b);}
    static __attribute__((target("avx512f"))) V shift(V a,V tail,int u){
        const V index=plus(_mm512_setr_epi32(0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15),fill(16-u));
        return _mm512_maskz_permutex2var_epi32(65535,tail,index,a);
    }

    struct Buffer { alignas(sizeof(V)) V v; };
    struct Way { Mask won_drop,won_add,continue_drop,continue_add; };
    struct Transfer {
        int first=0,end=0,channels=0;
        size_t offset=0;
        int first_index[periods+1]={};
        int key[incident]={};
    };
    // A key is (period - 1)*2 + incidence within this period (0,1).
    struct Row { int id[incident]; };
    struct Repeater {
        int period=0,key=0;
        Mask active=0,drop=0,extend=0;
        alignas(64) int open[lanes]={},low[lanes]={},hi[lanes]={};
    };
    struct Fixed {
        int period,key;
        Mask active,drop,extend;
        alignas(sizeof(V)) V open,lo,hi,bits;
    };
    static_assert(alignof(Buffer)>=sizeof(V) && alignof(Fixed)>=sizeof(V) && offsetof(Fixed,open)%sizeof(V)==0);
    std::vector<Row> owner_;
    std::vector<int> col_,top_,penalty_;
    std::vector<Transfer> strip_;
    std::vector<Way> masks_;
    std::vector<Buffer> score_[2],vertical_[2],typed_[2][periods],insert_[incident];
    static Mask bit(int l){return static_cast<Mask>(1u<<l);}
    static Mask lower(int l){return static_cast<Mask>((1u<<l)-1u);}
    static int word(uint32_t x){return std::bit_cast<int>(x);}
    static void grow(std::vector<Buffer>& v,size_t n){if(v.size()<n)v.resize(n);}
    // Avoid live histories on any dimension except the preceding strip.
    static __attribute__((target("avx512f"))) V row_up(const Buffer* current,const Buffer* prior,int earlier,int last,int u){
        const V tail=earlier+lanes<=last?prior[earlier+lanes].v:fill(kNever);
        return shift(current[earlier].v,tail,u);
    }

    __attribute__((target("avx512f"))) void transfer(const Text& a, std::string_view b, int p, int m, int n) {
        const int delta=n-m;
        const char* left=a.s.data()+p;
        const char* right=b.data()+p;
        int first_open=kGap, step=1, price=kGapBase;
        near_.clear();
        owner_.resize(m+1);
        for(auto& row:owner_)std::fill_n(row.id,incident,-1);
        for(size_t k=0;k<a.repeats.size()&&k<65535;++k){
            const Repeat& r=a.repeats[k];
            const int lo=std::max(0,r.from-p),hi=std::min(m,r.to-p);
            if(lo>hi)continue;
            const int charge=kUnits+60-std::min(60,static_cast<int>(r.copies));
            const int id=static_cast<int>(near_.size());
            near_.push_back({static_cast<int>(k),lo,hi,r.unit,charge,0,0});
            first_open=std::min(first_open,charge);step=std::max(step,r.unit);price=std::min(price,kUnit);
            for(int i=lo;i<=hi;++i){
                int* ids=owner_[i].id+2*(r.unit-1);
                const int where=ids[0]!=-1;
                if(ids[where]!=-1||(where&&i-lo>=r.unit))throw std::logic_error("nonmaximal periods");
                ids[where]=id;
            }
        }
        const auto mismatch=[&](int i,int j){return left[i]==right[j]?0:other_?other_[p+j]:kOtherBase;};
        const int len=std::min(m,n),x=m-len,y=n-len;
        int sum=delta?kGap+std::abs(delta)*kGapBase:0;
        for(int k=0;k<len;++k)sum+=mismatch(x+k,y+k);
        int ceiling=sum;
        if(delta)for(int k=0;k<len;++k){sum+=mismatch(k,k)-mismatch(x+k,y+k);ceiling=std::min(ceiling,sum);}
        const auto move=[&](int d){return first_open+price*((d+step-1)/step);};
        int band=0;
        while(band<kBand&&band<len&&move(band+1)+move(band+1+std::abs(delta))<=ceiling)++band;
        const int low=std::min(0,delta)-band, high=std::max(0,delta)+band;
        const int blocks=(m+lanes)/lanes;
        strip_.resize(blocks);
        size_t used=0;
        bool present[incident]={};
        for(int z=0;z<blocks;++z){
            Transfer& v=strip_[z];v={};v.offset=used;
            const int s=z*lanes, last=std::min(lanes-1,m-s);
            v.first=std::max(0,s+low);v.end=std::min(n+last,s+high+2*last);
            for(int key=0;key<incident;++key){
                bool has=false;
                for(int i=s;i<=s+last;++i)has|=owner_[i].id[key]>=0;
                if(!has)continue;
                present[key]=true;
                if(!(key&1))v.first_index[key/2+1]=v.channels+1;
                v.key[v.channels++]=key;
            }
            used+=static_cast<size_t>(v.end-v.first+1)*(v.channels+1);
        }
        if(masks_.size()<used)masks_.resize(used);
        const int pitch=n+2*lanes;
        col_.assign(pitch,0);top_.assign(pitch,0);penalty_.assign(pitch,0);
        uint64_t code=0;
        for(int j=1;j<=n;++j){
            code=(code<<8)|static_cast<unsigned char>(right[j-1]);
            const int loc=n+lanes-j;
            col_[loc]=word(static_cast<uint32_t>(code));top_[loc]=static_cast<int>((code>>32)&65535u);
            penalty_[loc]=other_?other_[p+j-1]:kOtherBase;
        }
        const size_t extent=static_cast<size_t>(n)+lanes+periods;
        for(int e=0;e<2;++e){
            grow(score_[e],extent);grow(vertical_[e],extent);
            for(int r=0;r<periods;++r)if(present[2*r])grow(typed_[e][r],extent);
        }
        for(int k=0;k<incident;++k)if(present[k])grow(insert_[k],extent);
        const V inf=fill(kNever),base=fill(kGapBase),open=fill(kGap),advance=fill(kUnit),zero=fill(0);
        const auto padded=[&](std::vector<Buffer>& v,int first) __attribute__((target("avx512f"))) {
            Buffer* b=v.data()+periods;
            for(int t=first-periods;t<first;++t)b[t].v=inf;
            return b;
        };

        for(int z=0;z<blocks;++z){
            const Transfer& v=strip_[z];
            const int s=z*lanes,last=std::min(m-s,lanes-1),side=z&1,prior=1-side;
            const int previous=z?strip_[z-1].end:-1;
            Buffer* best=padded(score_[side],v.first);
            Buffer* less=padded(vertical_[side],v.first);
            const Buffer* was=score_[prior].data()+periods;
            const Buffer* up=vertical_[prior].data()+periods;
            int aa[lanes]={};
            for(int l=0;l<=last;++l)if(s+l)aa[l]=static_cast<unsigned char>(left[s+l-1]);
            const V letter=fetch(aa);
            Fixed active[incident];
            Buffer* put[incident];Buffer* drop[periods]={};const Buffer* taken[periods]={};
            for(int h=0;h<v.channels;++h){
                Repeater rep;
                const int key=v.key[h],r=key/2,u=r+1;
                put[h]=padded(insert_[key],v.first);
                if(!(key&1)){
                    drop[r]=padded(typed_[side][r],v.first);
                    taken[r]=typed_[prior][r].data()+periods;
                }
                for(int l=0;l<=last;++l){
                    const int i=s+l,id=owner_[i].id[key];if(id<0)continue;
                    const Near& run=near_[id];
                    rep.active|=bit(l);
                    if(i-u>=run.from)rep.drop|=bit(l);
                    if(i-2*u>=run.from)rep.extend|=bit(l);
                    rep.open[l]=run.open;
                    const int from=a.repeats[run.number].from;
                    const int phase=(p+i-from)%u;
                    uint64_t rot=0;
                    for(int j=0;j<u;++j)rot=(rot<<8)|static_cast<unsigned char>(a.s[from+(phase+j)%u]);
                    rep.low[l]=word(static_cast<uint32_t>(rot));rep.hi[l]=static_cast<int>(rot>>32);
                }
                const uint32_t mask=u<4?(uint32_t{1}<<(8*u))-1u:u==4?~uint32_t{0}:(uint32_t{1}<<(8*(u-4)))-1u;
                active[h]={u,key,rep.active,rep.drop,rep.extend,fetch(rep.open),fetch(rep.low),fetch(rep.hi),fill(word(mask))};
            }
            Way* tick=masks_.data()+v.offset;
            V more=inf;
            for(int t=v.first;t<=v.end;++t,tick+=v.channels+1){
                const int lo=std::max({0,t-n,(t-s-high+1)>>1});
                const int hi=std::min({last,t,(t-s-low)>>1});
                const Mask live=lower(hi+1)&~lower(lo);

                const int offset=n+lanes-t;
                const V bytes=fetch(col_.data()+offset);
                const V old=row_up(best,was,t-2,previous,1);
                const V price_here=take(eq(letter,both(bytes,fill(255))),zero,fetch(penalty_.data()+offset));
                V cost=plus(old,price_here);
                if(!s&&!t)cost=take(1,zero,cost);
                const V prev=row_up(best,was,t-1,previous,1);
                const V ov=plus(prev,open),cv=row_up(less,up,t-1,previous,1);
                const V oh=plus(best[t-1].v,open),ch=more;
                const V vv=take(live,plus(smaller(ov,cv),base),inf);
                more=take(live,plus(smaller(oh,ch),base),inf);
                less[t].v=vv;
                tick[0].continue_drop=lt(cv,ov);tick[0].continue_add=lt(ch,oh);
                tick[0].won_drop=lt(vv,cost);cost=smaller(vv,cost);
                tick[0].won_add=lt(more,cost);cost=smaller(more,cost);
                for(int h=0;h<v.channels;++h){
                    const Fixed& f=active[h];const int u=f.period,r=u-1;
                    Way& w=tick[h+1];w.won_drop=0;w.continue_drop=0;
                    if(!(f.key&1)){
                        const V openv=plus(u==1?prev:row_up(best,was,t-u,previous,u),f.open);
                        const V carry=row_up(drop[r],taken[r],t-u,previous,u);
                        const Mask keep=f.extend&lt(carry,openv);
                        const V alt=take(f.drop&live,plus(take(keep,carry,openv),advance),inf);
                        drop[r][t].v=alt;
                        w.continue_drop=keep;w.won_drop=lt(alt,cost);cost=smaller(alt,cost);
                    }
                    const V openh=plus(best[t-u].v,f.open),carry=put[h][t-u].v;
                    Mask fit=f.active&live;
                    if(u<=4)fit&=eq(both(bytes,f.bits),f.lo);
                    else fit&=eq(bytes,f.lo)&eq(both(fetch(top_.data()+offset),f.bits),f.hi);
                    const V alt=take(fit,plus(smaller(openh,carry),advance),inf);
                    put[h][t].v=alt;
                    w.continue_add=lt(carry,openh);w.won_add=lt(alt,cost);cost=smaller(alt,cost);
                }
                best[t].v=take(live,cost,inf);
            }
        }

        const auto trace=[&](int i,int j){
            const Transfer& v=strip_[i/lanes];
            return masks_.data()+v.offset+static_cast<size_t>(j+i%lanes-v.first)*(v.channels+1);
        };
        for(int i=m,j=n;i||j;){
            const int stop_i=i,stop_j=j;
            const Transfer& block=strip_[i/lanes];
            const auto* marks=trace(i,j);
            const Mask hit=bit(i%lanes);
            int mark=block.channels;
            while(mark>=0&&!((marks[mark].won_add|marks[mark].won_drop)&hit))--mark;
            int repeat=-1;int way=0;
            if(mark<0){
                --i;--j;
                if(left[i]!=right[j])seen_.push_back({-1,static_cast<int16_t>(p+i),0,static_cast<int16_t>(p+j)});
            }else{
                const bool add=(marks[mark].won_add&hit)!=0;
                const int key=mark?block.key[mark-1]:-1;
                const int u=mark?key/2+1:1;
                if(mark)repeat=near_[owner_[i].id[key]].number;
                way=(mark?3:1)+add;
                bool again=true;
                while(again){
                    const Transfer& strip=strip_[i/lanes];
                    const int at_index=mark?strip.first_index[u]+(key&1):0;
                    const auto& step_back=trace(i,j)[at_index];
                    again=(add?step_back.continue_add:step_back.continue_drop)&bit(i%lanes);
                    if(add)j-=u;else i-=u;
                }
                if(mark)seen_.push_back({static_cast<int16_t>(repeat),static_cast<int16_t>(p+i),static_cast<int16_t>(add?stop_j-j:i-stop_i),static_cast<int16_t>(p+j)});
                else if(add)tell_gap(a,p+i,p+j,false,std::string(b.substr(p+j,stop_j-j)));
                else tell_gap(a,p+i,p+j,true,a.s.substr(p+i,stop_i-i));
            }

            (void)way;
        }
    }

#endif

    // A gap belongs to the longest repeat of which it takes or adds whole units, wherever the aligner has put it
    void tell_gap(const Text& a, int at, int shown, bool taken, const std::string& s) {
        const int g = static_cast<int>(s.size()), la = a.size();
        const auto find = [&](int x, const std::string& y) {
            int which = -1, copies = 0;
            for (size_t k = 0; k < a.repeats.size(); ++k) {
                const Repeat& r = a.repeats[k];
                if (g % r.unit) continue;
                bool ok = taken ? x >= r.from && x + g <= r.to : x >= r.from && x <= r.to;
                for (int i = 0; ok && !taken && i < g; ++i)
                    ok = y[static_cast<size_t>(i)] == a.s[static_cast<size_t>(r.from + (x - r.from + i) % r.unit)];
                if (ok && (r.to - r.from) / r.unit > copies) {
                    copies = (r.to - r.from) / r.unit;
                    which = static_cast<int>(k);
                }
            }
            return which;
        };
        int which = find(at, s), where = at;
        std::string y = s;
        for (int x = at, k = 0; k < kBand && which < 0 && x > 0 && a.s[static_cast<size_t>(x) - 1] == y.back(); ++k) {
            std::rotate(y.begin(), y.end() - 1, y.end());
            which = find(--x, y);
            if (which >= 0) where = x;
        }
        y = s;
        for (int x = at, k = 0; k < kBand && which < 0; ++k) {
            const int next = taken ? x + g : x;
            if (next >= la || a.s[static_cast<size_t>(next)] != y.front()) break;
            std::rotate(y.begin(), y.begin() + 1, y.end());
            which = find(++x, y);
            if (which >= 0) where = x;
        }
        seen_.push_back({static_cast<int16_t>(which), static_cast<int16_t>(where), static_cast<int16_t>(std::clamp(taken ? -g : g, -32000, 32000)), static_cast<int16_t>(shown + where - at)});
    }

    void find_path(const Text& a, std::string_view b, int p, int m, int n) {
        const int low = std::min(0, n - m) - kBand, high = std::max(0, n - m) + kBand, width = high - low + 1;
        const size_t cells = static_cast<size_t>(m + 1) * static_cast<size_t>(width);
        if (best_.size() < cells) {
            best_.resize(cells);
            less_.resize(cells);
            more_.resize(cells);
            way_.resize(cells);
            goes_on_.resize(cells);
        }
        near_.clear();
        size_t n_whole = 0, n_fits = 0;
        for (size_t k = 0; k < a.repeats.size() && k < 65535; ++k) {
            const Repeat& r = a.repeats[k];
            const int from = std::max(r.from, p) - p, to = std::min(r.to, p + m) - p;
            if (from > to) continue;
            near_.push_back({static_cast<int>(k), from, to, r.unit, kUnits + 60 - std::min(60, static_cast<int>(r.copies)), n_whole, n_fits});
            n_whole += static_cast<size_t>(to - from + 1) * static_cast<size_t>(width);
            n_fits += static_cast<size_t>(r.unit) * static_cast<size_t>(n + 1);
        }
        if (whole_.size() < n_whole) whole_.resize(n_whole);
        fits_.assign(n_fits, 0);
        for (const Near& r : near_) {  // may a unit end before base j of b, if the repeat has come to this base of its unit?
            const char* unit = &a.s[static_cast<size_t>(a.repeats[static_cast<size_t>(r.number)].from)];
            for (int phase = 0; phase < r.unit; ++phase)
                for (int j = r.unit; j <= n; ++j) {
                    bool ok = true;
                    for (int d = 1; d <= r.unit && ok; ++d)
                        ok = b[static_cast<size_t>(p + j - d)] == unit[((phase - d) % r.unit + r.unit) % r.unit];
                    fits_[r.fits + static_cast<size_t>(phase) * static_cast<size_t>(n + 1) + static_cast<size_t>(j)] = ok;
                }
        }
        const auto cell = [&](int i, int j) { return static_cast<size_t>(i) * static_cast<size_t>(width) + static_cast<size_t>(j - i - low); };
        const auto inside = [&](int i, int j) { return i >= 0 && j >= 0 && j - i >= low && j - i <= high; };
        std::array<int, 64> active{};
        for (int i = 0; i <= m; ++i) {
            int n_active = 0;
            for (size_t k = 0; k < near_.size() && n_active < 64; ++k)
                if (i >= near_[k].from && i <= near_[k].to) active[static_cast<size_t>(n_active++)] = static_cast<int>(k);
            for (int j = std::max(0, i + low); j <= std::min(n, i + high); ++j) {
                const size_t c = cell(i, j);
                int cost = i || j ? kNever : 0;
                uint32_t way = 0;
                less_[c] = more_[c] = kNever;
                goes_on_[c] = 0;
                if (i && j) cost = best_[c - static_cast<size_t>(width)] + (a.s[static_cast<size_t>(p + i - 1)] == b[static_cast<size_t>(p + j - 1)] ? 0 : other_ ? other_[p + j - 1] : kOtherBase);
                if (inside(i - 1, j)) {
                    const size_t from = cell(i - 1, j);
                    const int open = best_[from] + kGap, on = less_[from];
                    if (on < open) goes_on_[c] |= 1;
                    less_[c] = std::min(open, on) + kGapBase;
                    if (less_[c] < cost) {
                        cost = less_[c];
                        way = 1;
                    }
                }
                if (inside(i, j - 1)) {
                    const size_t from = cell(i, j - 1);
                    const int open = best_[from] + kGap, on = more_[from];
                    if (on < open) goes_on_[c] |= 2;
                    more_[c] = std::min(open, on) + kGapBase;
                    if (more_[c] < cost) {
                        cost = more_[c];
                        way = 2;
                    }
                }
                for (int k = 0; k < n_active; ++k) {
                    const Near& r = near_[static_cast<size_t>(active[static_cast<size_t>(k)])];
                    const auto whole_at = [&](int x, int y) -> Whole& {
                        return whole_[r.at + static_cast<size_t>(x - r.from) * static_cast<size_t>(width) + static_cast<size_t>(y - x - low)];
                    };
                    Whole& w = whole_at(i, j);
                    w = {kNever, kNever, 0, 0};
                    const uint32_t which = static_cast<uint32_t>(active[static_cast<size_t>(k)]) << 16;
                    if (i - r.unit >= r.from && inside(i - r.unit, j)) {
                        const Whole& before = whole_at(i - r.unit, j);
                        const int open = best_[cell(i - r.unit, j)] + r.open, on = before.less;
                        w.less = std::min(open, on) + kUnit;
                        w.taken = static_cast<uint16_t>(on < open ? before.taken + 1 : 1);
                        if (w.less < cost) {
                            cost = w.less;
                            way = 3U | static_cast<uint32_t>(w.taken) << 3 | which;
                        }
                    }
                    const int phase = (p + i - a.repeats[static_cast<size_t>(r.number)].from) % r.unit;
                    if (inside(i, j - r.unit) && fits_[r.fits + static_cast<size_t>(phase) * static_cast<size_t>(n + 1) + static_cast<size_t>(j)]) {
                        const Whole& before = whole_at(i, j - r.unit);
                        const int open = best_[cell(i, j - r.unit)] + r.open, on = before.more;
                        w.more = std::min(open, on) + kUnit;
                        w.added = static_cast<uint16_t>(on < open ? before.added + 1 : 1);
                        if (w.more < cost) {
                            cost = w.more;
                            way = 4U | static_cast<uint32_t>(w.added) << 3 | which;
                        }
                    }
                }
                best_[c] = cost;
                way_[c] = way;
            }
        }
        for (int i = m, j = n; i || j;) {
            const size_t c = cell(i, j);
            const uint32_t way = way_[c] & 7;
            if (way == 0) {
                --i;
                --j;
                if (a.s[static_cast<size_t>(p + i)] != b[static_cast<size_t>(p + j)]) seen_.push_back({-1, static_cast<int16_t>(p + i), 0, static_cast<int16_t>(p + j)});
            } else if (way == 1) {
                const int end = i;
                bool on = true;
                while (on) {
                    on = goes_on_[cell(i, j)] & 1;
                    --i;
                }
                tell_gap(a, p + i, p + j, true, a.s.substr(static_cast<size_t>(p + i), static_cast<size_t>(end - i)));
            } else if (way == 2) {
                const int end = j;
                bool on = true;
                while (on) {
                    on = goes_on_[cell(i, j)] & 2;
                    --j;
                }
                tell_gap(a, p + i, p + j, false, std::string(b.substr(static_cast<size_t>(p + j), static_cast<size_t>(end - j))));
            } else {
                const Near& r = near_[way_[c] >> 16];
                const int bases = static_cast<int>((way_[c] >> 3) & 8191) * r.unit;
                (way == 3 ? i : j) -= bases;
                seen_.push_back({static_cast<int16_t>(r.number), static_cast<int16_t>(p + i), static_cast<int16_t>(way == 3 ? -bases : bases), static_cast<int16_t>(p + j)});
            }
        }
    }

    // What happened to one repeat is one change
    Difference summary() {
        for (size_t i = 0; i < seen_.size(); ++i) {
            if (seen_[i].repeat < 0 || !seen_[i].size) continue;
            for (size_t j = i + 1; j < seen_.size(); ++j) {
                if (seen_[j].repeat != seen_[i].repeat || !seen_[j].size) continue;
                seen_[i].size = static_cast<int16_t>(seen_[i].size + seen_[j].size);
                if (seen_[j].at < seen_[i].at) {
                    seen_[i].at = seen_[j].at;
                    seen_[i].shown = seen_[j].shown;
                }
                seen_[j] = {-2, 0, 0, 0};
                if (!seen_[i].size) {
                    seen_[i] = {-2, 0, 0, 0};
                    break;
                }
            }
        }
        seen_.erase(std::remove_if(seen_.begin(), seen_.end(), [](const Change& x) { return x.repeat == -2; }), seen_.end());
        std::stable_sort(seen_.begin(), seen_.end(), [](const Change& x, const Change& y) { return x.at < y.at; });
        Difference d;
        d.events = static_cast<uint8_t>(std::min<size_t>(250, seen_.size()));
        for (const Change& x : seen_)
            if (x.size) d.spread += std::log(static_cast<float>(std::abs(static_cast<int>(x.size))));
        if (seen_.size() > kMostChanges) {
            d.n = -1;
            return d;
        }
        for (const Change& x : seen_) d.change[static_cast<size_t>(d.n++)] = x;
        return d;
    }
};

// String b without its changed bases: `to`, which is as long as string a and differs from it in some bases, with the gaps
// between a and b. What is added to a repeat or taken from it goes to its middle, if nothing else has happened there: a
// changed base may have made it seem longer than it is
inline std::string freed(const Text& a, const Difference& d, std::string_view b, const std::string& to) {
    struct Cut {
        int at, gone;
        std::string in;
    };
    std::vector<Cut> cut;
    for (int j = 0; j < d.n; ++j) {
        const Change& x = d.change[static_cast<size_t>(j)];
        const int size = std::abs(static_cast<int>(x.size));
        if (!size) continue;
        Cut c{x.at, x.size < 0 ? size : 0, {}};
        if (x.repeat >= 0) {
            const Repeat& r = a.repeats[static_cast<size_t>(x.repeat)];
            const auto other = [&](const Change& y) { return &y != &x && y.size && y.at >= r.from && y.at <= r.to; };
            if (std::none_of(d.change.begin(), d.change.begin() + d.n, other)) c.at = r.from + std::max(0, r.to - r.from - c.gone) / 2;
            for (int i = 0; i < x.size; ++i) c.in += a.s[static_cast<size_t>(r.from + (c.at - r.from + i) % r.unit)];
        } else if (x.size > 0) {
            c.in = b.substr(static_cast<size_t>(x.shown), static_cast<size_t>(size));
        }
        cut.push_back(std::move(c));
    }
    std::stable_sort(cut.begin(), cut.end(), [](const Cut& x, const Cut& y) { return x.at < y.at; });
    std::string out;
    size_t next = 0;
    for (const Cut& c : cut) {
        const size_t at = std::max(next, static_cast<size_t>(c.at));
        out.append(to, next, at - next);
        out += c.in;
        next = std::min(to.size(), at + static_cast<size_t>(c.gone));
    }
    return out.append(to, next);
}

struct Gap {  // against the reference: where, how many bases are gone, which came in
    int at, gone;
    std::string in;
    bool operator==(const Gap&) const = default;
};
// The gaps by which a string differs from the reference, as few as possible, each as far to the left as it goes. A
// changed base costs 8, a gap 12 and 1 for each base
inline std::vector<Gap> fewest_gaps(const std::string& s, const std::string& ref) {
    const int a = static_cast<int>(s.size()), r = static_cast<int>(ref.size());
    int q = 0;
    while (q < a && q < r && s[static_cast<size_t>(a - 1 - q)] == ref[static_cast<size_t>(r - 1 - q)]) ++q;
    const int na = a - q, nr = r - q;
    std::vector<Gap> out;
    std::vector<int> on(static_cast<size_t>(a) + 1, -1);  // the base of the reference on which each base stands
    for (int i = 0; i < q; ++i) on[static_cast<size_t>(a - 1 - i)] = r - 1 - i;
    on[static_cast<size_t>(a)] = r;
    if (na && nr) {
        constexpr int kNever = 1 << 28;
        const size_t w = static_cast<size_t>(nr) + 1, cells = (static_cast<size_t>(na) + 1) * w;
        std::vector<int> best(cells, kNever), more(cells, kNever), less(cells, kNever);
        best[0] = 0;
        for (int i = 0; i <= na; ++i)
            for (int j = 0; j <= nr; ++j) {
                if (!i && !j) continue;
                const size_t c = static_cast<size_t>(i) * w + static_cast<size_t>(j);
                if (i) more[c] = std::min(best[c - w] + 13, more[c - w] + 1);
                if (j) less[c] = std::min(best[c - 1] + 13, less[c - 1] + 1);
                best[c] = std::min(more[c], less[c]);
                if (i && j) best[c] = std::min(best[c], best[c - w - 1] + (s[static_cast<size_t>(i) - 1] == ref[static_cast<size_t>(j) - 1] ? 0 : 8));
            }
        int state = 0;
        for (int i = na, j = nr; i || j;) {
            const size_t c = static_cast<size_t>(i) * w + static_cast<size_t>(j);
            if (!state) {
                if (i && j && best[c] == best[c - w - 1] + (s[static_cast<size_t>(i) - 1] == ref[static_cast<size_t>(j) - 1] ? 0 : 8)) {
                    on[static_cast<size_t>(--i)] = --j;
                    continue;
                }
                state = i && best[c] == more[c] ? 1 : 2;
            }
            if (state == 1) {
                if (more[c] == best[c - w] + 13) state = 0;
                --i;
            } else {
                if (less[c] == best[c - 1] + 13) state = 0;
                --j;
            }
        }
    }
    int next = 0;
    std::string in;
    for (int i = 0; i <= a; ++i) {
        const int at = on[static_cast<size_t>(i)];
        if (at < 0) {
            in += s[static_cast<size_t>(i)];
            continue;
        }
        if (at > next || !in.empty()) out.push_back({next, at - next, in});
        in.clear();
        next = at + 1;
    }
    for (Gap& g : out) {
        if (g.gone && !g.in.empty()) continue;
        while (g.at > 0 && (g.gone ? ref[static_cast<size_t>(g.at) - 1] == ref[static_cast<size_t>(g.at + g.gone) - 1] : ref[static_cast<size_t>(g.at) - 1] == g.in.back())) {
            --g.at;
            if (!g.gone) std::rotate(g.in.begin(), g.in.end() - 1, g.in.end());
        }
    }
    return out;
}

// Libraries of DNA may hold molecules copied from messenger RNA. What such a one lacks is an intron: it begins with GT and ends
// with AG, or with their complements on the other strand, at one of the places where the gap can be written
constexpr int kLeastIntron = 30, kWays = 8;  // bases; gaps that can be written in more ways are changes of a repeat
inline double ends_by_chance(int ways) { return 1 - std::pow(1 - 2. / 256, ways); }
inline bool ends_like_intron(std::string_view s, int from, int to, int size) {  // whether one of the ways to take so many bases from between two places does
    for (int p = from; p + size <= to; ++p) {
        const char first = s[static_cast<size_t>(p)], last = s[static_cast<size_t>(p + size) - 1];
        if (first == last && (first == 'G' || first == 'C') && s[static_cast<size_t>(p) + 1] == 'T' && s[static_cast<size_t>(p + size) - 2] == 'A') return true;
    }
    return false;
}

}  // namespace solvus::gap
