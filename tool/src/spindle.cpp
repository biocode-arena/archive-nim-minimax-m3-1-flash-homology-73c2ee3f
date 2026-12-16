// Spindle - protein homology search by seed / filter / extend.
//
// Pipeline
//   1. queries are read and a k-mer index over them is built (open addressing).
//   2. the database is streamed; for every database residue window the k-mer is
//      looked up in the query index.  Every hit gives a (query, qpos, tpos)
//      triple whose diagonal is tpos-qpos.
//   3. hits are grouped per query; per diagonal the best ungapped (gapless)
//      local score is accumulated with a Kadane scan.  The best diagonal score
//      is the prefilter score of the pair.
//   4. the top N pairs per query (by prefilter score) are kept in a heap.
//   5. a second streaming pass over the database performs an affine-gap
//      Smith-Waterman for every kept pair, producing the final raw scores.
//   6. hits are emitted per query, sorted by decreasing bit score.
//
// The database is never held in memory: both passes stream it in bounded
// blocks and the target sequences are re-read instead of cached.

#include <algorithm>
#include <atomic>
#include <cctype>
#include <cmath>
#include <condition_variable>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <string>
#include <thread>
#include <chrono>
#include <vector>

#include "blosum62.h"

namespace {

// ---------------------------------------------------------------- parameters

struct Params {
    int k = -1;            // seed word length; -1 = choose from database size
    int k_small = 3;       // used when the database is small
    int k_large = 4;       // used when the database is large
    size_t k_large_bytes = 100u << 20;
    int topn = 3000;       // candidates kept per query for gapped alignment
    int maxhits = 4000;    // reporting cap per query
    int threads = 8;
    double min_bits = 30.0; // reporting threshold
    int proxy = 1;         // prefilter ranking variant
    const char *dump = nullptr;
    int gap_open = 11;
    int gap_extend = 1;
    double lambda = 0.3176;
    double logK = std::log(0.041);
};

Params P;

enum : int { AA_B = 20, AA_Z = 21, AA_X = 22, AA_U = 23 };
static const int AA_C = 2;  // cysteine
static const int AA_K = 10;  // lysine

int8_t enc_table[256];

void init_encoding() {
    static const char *std_letters = "ARNDCQEGHILKMFPSTWYV";
    for (int i = 0; i < 256; ++i) enc_table[i] = AA_U;
    for (int i = 0; i < 20; ++i) enc_table[(unsigned char)std_letters[i]] = (int8_t)i;
    enc_table[(unsigned char)'B'] = AA_B;
    enc_table[(unsigned char)'Z'] = AA_Z;
    enc_table[(unsigned char)'X'] = AA_X;
    enc_table[(unsigned char)'U'] = AA_C;   // selenocysteine -> cysteine
    enc_table[(unsigned char)'O'] = AA_K;   // pyrrolysine -> lysine
    for (int i = 0; i < 256; ++i) {
        unsigned char c = (unsigned char)i;
        if (c >= 'a' && c <= 'z') enc_table[c] = enc_table[c - 32];
    }
}

// ------------------------------------------------------------------ k-mer hash

inline uint32_t fmix32(uint32_t h) {
    h ^= h >> 16;
    h *= 0x85ebca6bU;
    h ^= h >> 13;
    h *= 0xc2b2ae35U;
    h ^= h >> 16;
    return h;
}

struct KmerIndex {
    int k = 0;
    uint32_t nslots = 0;
    uint32_t mask = 0;
    std::vector<uint32_t> key;   // code+1, 0 == empty
    std::vector<uint32_t> head;  // first chain element
    std::vector<uint32_t> cq;    // chain: query id
    std::vector<uint32_t> cp;    // chain: query position
    std::vector<uint32_t> cn;    // chain: next

    void build(const std::vector<std::vector<uint8_t>> &seqs, int kk) {
        k = kk;
        size_t total = 0;
        for (const auto &s : seqs)
            if (s.size() >= (size_t)k) total += s.size() - k + 1;
        uint32_t want = 1024;
        while ((uint64_t)want * 7 < (uint64_t)total * 10) want <<= 1;
        nslots = want;
        mask = want - 1;
        key.assign(nslots, 0);
        head.assign(nslots, 0xffffffffu);
        cq.reserve(total);
        cp.reserve(total);
        cn.reserve(total);
        const uint64_t code_mask = (1ULL << (5 * k)) - 1;
        for (size_t q = 0; q < seqs.size(); ++q) {
            const auto &s = seqs[q];
            if (s.size() < (size_t)k) continue;
            uint64_t code = 0;
            for (int i = 0; i < k; ++i) code = (code << 5) | s[i];
            for (size_t i = 0; i + (size_t)k <= s.size(); ++i) {
                if (i) code = ((code << 5) | s[i + k - 1]) & code_mask;
                uint32_t c = (uint32_t)code;
                uint32_t slot = fmix32(c) & mask;
                while (key[slot] != 0) {
                    if (key[slot] == c + 1) break;
                    slot = (slot + 1) & mask;
                }
                uint32_t idx = (uint32_t)cq.size();
                if (key[slot] == 0) {
                    key[slot] = c + 1;
                    head[slot] = 0xffffffffu;
                }
                cq.push_back((uint32_t)q);
                cp.push_back((uint32_t)i);
                cn.push_back(head[slot]);
                head[slot] = idx;
            }
        }
    }
};

// --------------------------------------------------------------- db streaming

struct Block {
    std::vector<char> data;
    uint64_t base_tid = 0;  // global index of the first record in the block
    size_t begin = 0, end = 0;
};

// Streams a FASTA file as blocks of complete records with bounded memory.
class DbReader {
  public:
    DbReader(const char *path, size_t block_size, int nslots)
        : path_(path), block_size_(block_size) {
        blocks_.resize(nslots);
        for (auto &b : blocks_) b.data.reserve(block_size_ * 2 + 4096);
        free_.resize(nslots);
        for (int i = 0; i < nslots; ++i) free_[i] = i;
    }

    bool start() {
        f_ = fopen(path_, "rb");
        if (!f_) return false;
        producer_ = std::thread([this] { this->produce(); });
        return true;
    }

    // consumer side
    bool next(int *slot) {
        std::unique_lock<std::mutex> lk(mu_);
        cv_work_.wait(lk, [&] { return !ready_.empty() || eof_ || stop_; });
        if (ready_.empty()) return false;
        *slot = ready_.front();
        ready_.erase(ready_.begin());
        return true;
    }

    void release(int slot) {
        {
            std::lock_guard<std::mutex> lk(mu_);
            free_.push_back(slot);
        }
        cv_free_.notify_one();
    }

    uint64_t records() const { return nrecords_; }
    const Block &block(int slot) const { return blocks_[slot]; }

    void stop() {
        {
            std::lock_guard<std::mutex> lk(mu_);
            stop_ = true;
        }
        cv_free_.notify_all();
        cv_work_.notify_all();
        if (producer_.joinable()) producer_.join();
    }

    ~DbReader() { stop(); }

  private:
    void produce() {
        std::vector<char> carry;
        std::vector<char> buf(block_size_);
        uint64_t rec = 0;
        while (true) {
            size_t n = fread(buf.data(), 1, block_size_, f_);
            if (n == 0) break;
            std::vector<char> combined;
            combined.reserve(carry.size() + n);
            combined.insert(combined.end(), carry.begin(), carry.end());
            combined.insert(combined.end(), buf.begin(), buf.begin() + n);
            // positions of '>' that start a line
            std::vector<size_t> starts;
            size_t pos = 0;
            while (pos < combined.size()) {
                const char *f = (const char *)memchr(combined.data() + pos, '>', combined.size() - pos);
                if (!f) break;
                size_t idx = (size_t)(f - combined.data());
                if (idx == 0 || combined[idx - 1] == '\n') starts.push_back(idx);
                pos = idx + 1;
            }
            size_t cut = combined.size();
            size_t nrec = 0;
            size_t carry_from = combined.size();
            if (!starts.empty()) {
                size_t big = starts.size();
                for (size_t i = 0; i < starts.size(); ++i) {
                    if (starts[i] >= block_size_) { big = i; break; }
                }
                if (big < starts.size()) {
                    cut = starts[big];
                    nrec = big;
                    carry_from = cut;
                } else {
                    cut = starts.back();
                    nrec = starts.size() - 1;
                    carry_from = cut;
                }
                if (nrec == 0) { cut = combined.size(); carry_from = combined.size(); }
            } else {
                cut = combined.size();
                carry_from = 0;
            }
            if (cut > 0) {
                int slot;
                {
                    std::unique_lock<std::mutex> lk(mu_);
                    cv_free_.wait(lk, [&] { return !free_.empty() || stop_; });
                    if (stop_) return;
                    slot = free_.front();
                    free_.erase(free_.begin());
                }
                Block &b = blocks_[slot];
                b.data.assign(combined.begin(), combined.begin() + cut);
                b.begin = 0;
                b.end = b.data.size();
                b.base_tid = rec;
                rec += nrec;
                {
                    std::lock_guard<std::mutex> lk(mu_);
                    ready_.push_back(slot);
                }
                cv_work_.notify_one();
            }
            carry.assign(combined.begin() + carry_from, combined.end());
        }
        // flush the remaining complete records
        if (!carry.empty()) {
            std::vector<size_t> starts;
            size_t pos = 0;
            while (pos < carry.size()) {
                const char *f = (const char *)memchr(carry.data() + pos, '>', carry.size() - pos);
                if (!f) break;
                size_t idx = (size_t)(f - carry.data());
                if (idx == 0 || carry[idx - 1] == '\n') starts.push_back(idx);
                pos = idx + 1;
            }
            if (!starts.empty() && starts.size() >= 1) {
                int slot;
                {
                    std::unique_lock<std::mutex> lk(mu_);
                    cv_free_.wait(lk, [&] { return !free_.empty() || stop_; });
                    if (stop_) return;
                    slot = free_.front();
                    free_.erase(free_.begin());
                }
                Block &b = blocks_[slot];
                b.data = carry;
                b.begin = 0;
                b.end = b.data.size();
                b.base_tid = rec;
                rec += starts.size();
                {
                    std::lock_guard<std::mutex> lk(mu_);
                    ready_.push_back(slot);
                }
                cv_work_.notify_one();
            }
        }
        nrecords_ = rec;
        {
            std::lock_guard<std::mutex> lk(mu_);
            eof_ = true;
        }
        cv_work_.notify_all();
    }

    std::vector<Block> blocks_;
    std::vector<int> free_;
    std::vector<int> ready_;
    std::mutex mu_;
    std::condition_variable cv_free_, cv_work_;
    bool eof_ = false;
    bool stop_ = false;
    const char *path_;
    size_t block_size_;
    FILE *f_ = nullptr;
    std::thread producer_;
    uint64_t nrecords_ = 0;
};

// Splits a block into records.
void parse_block(const Block &b, std::vector<std::vector<uint8_t>> &seqs,
                 std::vector<std::pair<const char *, uint32_t>> &names) {
    const char *base = b.data.data();
    size_t i = b.begin;
    while (i < b.end) {
        size_t j = i;
        while (j < b.end && base[j] != '\n') ++j;
        size_t line_end = j;
        size_t next = (j < b.end) ? j + 1 : j;
        if (base[i] == '>') {
            size_t e = i + 1;
            while (e < line_end && !isspace((unsigned char)base[e])) ++e;
            names.push_back({base + i + 1, (uint32_t)(e - i - 1)});
            std::vector<uint8_t> seq;
            size_t p = next;
            while (p < b.end && base[p] != '>') {
                size_t q = p;
                while (q < b.end && base[q] != '\n' && base[q] != '>') ++q;
                for (size_t z = p; z < q; ++z) {
                    unsigned char c = (unsigned char)base[z];
                    if (c == ' ' || c == '\r' || c == '\t') continue;
                    seq.push_back((uint8_t)enc_table[c]);
                }
                p = (q < b.end && base[q] == '\n') ? q + 1 : q;
            }
            seqs.push_back(std::move(seq));
            i = p;
        } else {
            i = next;
        }
    }
}

// ------------------------------------------------------------------ alignment

// affine gap Smith-Waterman, returns the best raw score.
// Branch-free inner loop: the max operations dominate and the data dependent
// branches cost more than the arithmetic.
int sw_affine(const uint8_t *a, int la, const uint8_t *b, int lb) {
    if (la <= 0 || lb <= 0) return 0;
    const int GO = P.gap_open, GE = P.gap_extend;
    static thread_local std::vector<int32_t> H, G;
    if ((int)H.size() < lb + 1) {
        H.assign(lb + 1, 0);
        G.assign(lb + 1, -1000000);
    }
    int32_t *Hrow = H.data();
    int32_t *Grow = G.data();
    for (int j = 0; j <= lb; ++j) { Hrow[j] = 0; Grow[j] = -1000000; }
    int best = 0;
    for (int i = 1; i <= la; ++i) {
        const int8_t *mrow = SPINDLE_BL62[a[i - 1]];
        int diag = 0;   // H[i-1][j-1]
        int left = 0;   // H[i][j-1]
        int e = -1000000;  // E[i][j-1]
        int32_t *hp = Hrow;
        int32_t *gp = Grow;
        for (int j = 1; j <= lb; ++j) {
            int up = hp[j];
            int en = left - GO;
            int t = e - GE;
            en = t > en ? t : en;
            int g = up - GO;
            t = gp[j] - GE;
            g = t > g ? t : g;
            int h = diag + mrow[b[j - 1]];
            h = en > h ? en : h;
            h = g > h ? g : h;
            h = h < 0 ? 0 : h;
            gp[j] = g;
            e = en;
            diag = up;
            left = h;
            hp[j] = h;
            best = h > best ? h : best;
        }
    }
    return best;
}

// --------------------------------------------------------------------- heaps

struct Cand {
    int32_t score;
    int32_t tid;
    int32_t aux;
};

inline bool cand_worse(const Cand &a, const Cand &b) { return a.score > b.score; }

struct QueryHeap {
    std::vector<Cand> h;
    int32_t threshold = INT32_MIN;
    inline void offer(int32_t score, int32_t tid, int32_t aux) {
        if ((int32_t)h.size() < P.topn) {
            h.push_back({score, tid, aux});
            std::push_heap(h.begin(), h.end(), cand_worse);
            threshold = h.front().score;
        } else if (score > h.front().score) {
            std::pop_heap(h.begin(), h.end(), cand_worse);
            h.back() = {score, tid, aux};
            std::push_heap(h.begin(), h.end(), cand_worse);
            threshold = h.front().score;
        }
    }
};

struct HitRec {
    uint32_t qid;
    uint32_t tid;
    int32_t score;
    int32_t aux;
};

}  // namespace

// ------------------------------------------------------------------------ main

int main(int argc, char **argv) {
    if (argc < 5) {
        fprintf(stderr,
                "usage: %s <queries.faa> <db.faa> <out.tsv> <threads> [options]\n", argv[0]);
        return 2;
    }
    const char *qf = argv[1];
    const char *df = argv[2];
    const char *outf = argv[3];
    P.threads = atoi(argv[4]);
    if (P.threads < 1) P.threads = 1;
    for (int i = 5; i < argc; ++i) {
        std::string a = argv[i];
        auto val = [&](void) -> const char * { return (i + 1 < argc) ? argv[++i] : ""; };
        if (a == "--k") P.k = atoi(val());
        else if (a == "--topn") P.topn = atoi(val());
        else if (a == "--minbits") P.min_bits = atof(val());
        else if (a == "--maxhits") P.maxhits = atoi(val());
        else if (a == "--proxy") P.proxy = atoi(val());
        else if (a == "--dump") P.dump = val();
    }
    if (P.k < 0) {
        FILE *sz = fopen(df, "rb");
        if (sz) {
            fseek(sz, 0, SEEK_END);
            long long szb = ftell(sz);
            fclose(sz);
            P.k = (szb >= 0 && (size_t)szb <= P.k_large_bytes) ? P.k_small : P.k_large;
        } else {
            P.k = P.k_large;
        }
    }
    init_encoding();

    // ---- read queries
    std::vector<std::vector<uint8_t>> queries;
    std::vector<std::string> qnames;
    {
        FILE *f = fopen(qf, "rb");
        if (!f) { fprintf(stderr, "cannot open queries\n"); return 2; }
        std::string cur;
        std::vector<uint8_t> seq;
        char line[65536];
        while (fgets(line, sizeof line, f)) {
            if (line[0] == '>') {
                if (!cur.empty()) { queries.push_back(seq); qnames.push_back(cur); }
                const char *p = line + 1;
                const char *e = p;
                while (*e && !isspace((unsigned char)*e)) ++e;
                cur.assign(p, e - p);
                seq.clear();
            } else {
                for (const char *p = line; *p; ++p) {
                    unsigned char c = (unsigned char)*p;
                    if (c == ' ' || c == '\n' || c == '\r' || c == '\t') continue;
                    seq.push_back((uint8_t)enc_table[c]);
                }
            }
        }
        if (!cur.empty()) { queries.push_back(seq); qnames.push_back(cur); }
        fclose(f);
    }
    const size_t nq = queries.size();
    auto now = [](){ return std::chrono::steady_clock::now(); };
    auto el = [](auto a, auto b){ return std::chrono::duration<double>(b-a).count(); };
    fprintf(stderr, "[spindle] %zu queries, k=%d topn=%d threads=%d\n", nq, P.k, P.topn, P.threads);

    // ---- build the query k-mer index
    KmerIndex idx;
    idx.build(queries, P.k);

    // ---- phase 1: stream database, prefilter
    auto t0 = now();
    std::vector<QueryHeap> heaps(nq);
    std::vector<std::mutex> qmutex(nq);
    std::atomic<uint64_t> db_residues(0);
    std::atomic<uint64_t> db_records(0);

    {
        DbReader reader(df, 512u << 10, 8 * P.threads + 8);
        if (!reader.start()) { fprintf(stderr, "cannot open database\n"); return 2; }
        std::vector<std::thread> th;
        for (int t = 0; t < P.threads; ++t) {
            th.emplace_back([&]() {
                struct Hit { uint32_t qid; uint32_t qpos; uint32_t tpos; };
                std::vector<Hit> hits, bucket;
                std::vector<uint32_t> touched, qslot, bstart, bcnt;
                qslot.assign(nq, 0);
                std::vector<std::vector<uint8_t>> seqs;
                std::vector<std::pair<const char *, uint32_t>> names;
                int slot;
                while (reader.next(&slot)) {
                    const Block &b = reader.block(slot);
                    seqs.clear();
                    names.clear();
                    parse_block(b, seqs, names);
                    db_records.fetch_add(seqs.size());
                    for (auto &s : seqs) db_residues.fetch_add(s.size());
                    for (size_t si = 0; si < seqs.size(); ++si) {
                        const std::vector<uint8_t> &t = seqs[si];
                        int lt = (int)t.size();
                        if (lt < P.k) continue;
                        hits.clear();
                        touched.clear();
                        uint64_t code = 0;
                        const uint64_t cmask = (1ULL << (5 * P.k)) - 1;
                        for (int i = 0; i < P.k; ++i) code = (code << 5) | t[i];
                        for (int i = 0; i + P.k <= lt; ++i) {
                            if (i) code = ((code << 5) | t[i + P.k - 1]) & cmask;
                            uint32_t c = (uint32_t)code;
                            uint32_t sl = fmix32(c) & idx.mask;
                            while (idx.key[sl] != 0) {
                                if (idx.key[sl] == c + 1) {
                                    uint32_t e = idx.head[sl];
                                    while (e != 0xffffffffu) {
                                        hits.push_back({idx.cq[e], idx.cp[e], (uint32_t)i});
                                        e = idx.cn[e];
                                    }
                                    break;
                                }
                                sl = (sl + 1) & idx.mask;
                            }
                        }
                        if (hits.empty()) continue;
                        for (const Hit &h : hits) {
                            uint32_t s = qslot[h.qid];
                            if (s == 0) {
                                s = (uint32_t)touched.size() + 1;
                                qslot[h.qid] = s;
                                touched.push_back(h.qid);
                            }
                        }
                        bcnt.assign(touched.size(), 0);
                        for (const Hit &h : hits) bcnt[qslot[h.qid] - 1]++;
                        bstart.assign(touched.size() + 1, 0);
                        for (size_t i = 0; i < touched.size(); ++i) bstart[i + 1] = bstart[i] + bcnt[i];
                        bucket.resize(hits.size());
                        {
                            std::vector<uint32_t> cur = bstart;
                            for (const Hit &h : hits) bucket[cur[qslot[h.qid] - 1]++] = h;
                        }
                        for (uint32_t qi = 0; qi < touched.size(); ++qi) {
                            uint32_t qid = touched[qi];
                            uint32_t s0 = bstart[qi], s1 = bstart[qi + 1];
                            qslot[qid] = 0;
                            const std::vector<uint8_t> &qq = queries[qid];
                            int lq = (int)qq.size();
                            if (lq < P.k) continue;
                            std::sort(bucket.begin() + s0, bucket.begin() + s1,
                                      [](const Hit &a, const Hit &b) {
                                          int da = (int)a.tpos - (int)a.qpos;
                                          int db = (int)b.tpos - (int)b.qpos;
                                          if (da != db) return da < db;
                                          return a.qpos < b.qpos;
                                      });
                            int bestug = 0;
                            int sumug = 0;
                            int top3[3] = {0, 0, 0};
                            uint32_t p = s0;
                            while (p < s1) {
                                int d = (int)bucket[p].tpos - (int)bucket[p].qpos;
                                uint32_t q = p;
                                int qmin = (int)bucket[p].qpos, qmax = (int)bucket[p].qpos;
                                while (q < s1 && (int)bucket[q].tpos - (int)bucket[q].qpos == d) {
                                    qmin = std::min(qmin, (int)bucket[q].qpos);
                                    qmax = std::max(qmax, (int)bucket[q].qpos);
                                    ++q;
                                }
                                int lo = std::max(0, qmin - P.k + 1);
                                int hi = std::min(lq - 1, qmax + P.k - 1);
                                int run = 0, best = 0;
                                for (int x = lo; x <= hi; ++x) {
                                    int y = x + d;
                                    if (y < 0 || y >= lt) continue;
                                    int sc = SPINDLE_BL62[qq[x]][t[y]];
                                    run += sc;
                                    if (run < 0) run = 0;
                                    if (run > best) best = run;
                                }
                                if (best > bestug) bestug = best;
                                sumug += best;
                                if (best > top3[0]) { top3[2]=top3[1]; top3[1]=top3[0]; top3[0]=best; }
                                else if (best > top3[1]) { top3[2]=top3[1]; top3[1]=best; }
                                else if (best > top3[2]) { top3[2]=best; }
                                p = q;
                            }
                            if (bestug > 0) {
                                int32_t gid = (int32_t)(b.base_tid + si);
                                int key;
                                switch (P.proxy) {
                                    case 0: key = bestug; break;
                                    case 2: key = bestug + top3[1] / 2; break;
                                    case 3: key = top3[0] + top3[1] + top3[2]; break;
                                    case 4: key = sumug; break;
                                    default: key = bestug + top3[1] / 2; break;
                                }
                                std::lock_guard<std::mutex> lk(qmutex[qid]);
                                heaps[qid].offer(key, gid, bestug);
                            }
                        }
                    }
                    reader.release(slot);
                }
            });
        }
        for (auto &x : th) x.join();
    }
    auto t1 = now();
    const uint64_t nrec = db_records.load();
    fprintf(stderr, "[spindle] db records=%lu residues=%lu\n", (unsigned long)nrec,
            (unsigned long)db_residues.load());

    fprintf(stderr, "[spindle] phase1 %.2f s\n", el(t0, t1));
    // ---- build the reverse map target -> selected queries
    std::vector<uint32_t> pair_tid, pair_qid, pair_aux;
    {
        size_t total = 0;
        for (auto &h : heaps) total += h.h.size();
        pair_tid.reserve(total);
        pair_qid.reserve(total);
        pair_aux.reserve(total);
        for (size_t q = 0; q < heaps.size(); ++q)
            for (auto &c : heaps[q].h) {
                pair_tid.push_back((uint32_t)c.tid);
                pair_qid.push_back((uint32_t)q);
                pair_aux.push_back((uint32_t)c.aux);
            }
        std::vector<uint32_t> ord(pair_tid.size());
        for (size_t i = 0; i < ord.size(); ++i) ord[i] = (uint32_t)i;
        std::sort(ord.begin(), ord.end(),
                  [&](uint32_t a, uint32_t b) { return pair_tid[a] < pair_tid[b]; });
        std::vector<uint32_t> st(pair_tid.size()), sq(pair_tid.size()), sa(pair_tid.size());
        for (size_t i = 0; i < ord.size(); ++i) {
            st[i] = pair_tid[ord[i]];
            sq[i] = pair_qid[ord[i]];
            sa[i] = pair_aux[ord[i]];
        }
        pair_tid.swap(st);
        pair_qid.swap(sq);
        pair_aux.swap(sa);
    }
    fprintf(stderr, "[spindle] %zu candidate pairs selected\n", pair_tid.size());

    // ---- phase 2: gapped alignment of the selected pairs
    const size_t npair = pair_tid.size();
    std::string name_arena;
    std::vector<uint32_t> pair_name_off;
    std::mutex name_mu;
    std::vector<std::vector<HitRec>> results(nq);
    {
        DbReader reader(df, 512u << 10, 8 * P.threads + 8);
        if (!reader.start()) { fprintf(stderr, "cannot reopen database\n"); return 2; }
        std::vector<uint32_t> tstart(nrec + 2, 0);
        {
            size_t i = 0;
            for (uint64_t t = 0; t <= nrec; ++t) {
                tstart[t] = (uint32_t)i;
                while (i < npair && pair_tid[i] == t) ++i;
            }
            tstart[nrec + 1] = (uint32_t)npair;
        }
        pair_name_off.assign(npair, 0);
        std::vector<std::thread> th;
        std::vector<std::vector<std::vector<HitRec>>> tres(P.threads);
        for (int t = 0; t < P.threads; ++t) {
            th.emplace_back([&, t]() {
                auto &myres = tres[t];
                myres.resize(nq);
                std::vector<std::vector<uint8_t>> seqs;
                std::vector<std::pair<const char *, uint32_t>> names;
                int slot;
                while (reader.next(&slot)) {
                    const Block &b = reader.block(slot);
                    seqs.clear();
                    names.clear();
                    parse_block(b, seqs, names);
                    for (size_t si = 0; si < seqs.size(); ++si) {
                        uint64_t gid = b.base_tid + si;
                        if (gid >= nrec) break;
                        uint32_t i = tstart[gid];
                        uint32_t e = tstart[gid + 1];
                        if (i == e) continue;
                        const std::vector<uint8_t> &tt = seqs[si];
                        uint32_t noff;
                        {
                            std::lock_guard<std::mutex> lk(name_mu);
                            noff = (uint32_t)name_arena.size();
                            name_arena.append(names[si].first, names[si].second);
                            name_arena.push_back('\0');
                        }
                        for (; i < e; ++i) {
                            pair_name_off[i] = noff;
                            uint32_t qid = pair_qid[i];
                            const std::vector<uint8_t> &qq = queries[qid];
                            int sc = sw_affine(qq.data(), (int)qq.size(), tt.data(), (int)tt.size());
                            myres[qid].push_back({qid, (uint32_t)i, sc, (int32_t)pair_aux[i]});
                        }
                    }
                    reader.release(slot);
                }
            });
        }
        for (auto &x : th) x.join();
        for (auto &tr : tres)
            for (size_t q = 0; q < nq; ++q)
                if (!tr[q].empty()) results[q].insert(results[q].end(), tr[q].begin(), tr[q].end());
    }
    fprintf(stderr, "[spindle] gapped alignment done\n");

    fprintf(stderr, "[spindle] phase2 %.2f s\n", el(t1, now()));
    // ---- optional dump of all candidate pairs
    if (P.dump) {
        FILE *dfp = fopen(P.dump, "wb");
        if (dfp) {
            fprintf(dfp, "qid\ttid\tproxy\tug\tsw\n");
            for (size_t q = 0; q < nq; ++q)
                for (auto &r : results[q])
                    fprintf(dfp, "%u\t%u\t%d\t%d\t%d\n", q, pair_tid[r.tid], r.aux, r.aux, r.score);
            fclose(dfp);
        }
    }

    // ---- phase 3: report
    {
        FILE *out = fopen(outf, "wb");
        if (!out) { fprintf(stderr, "cannot open output\n"); return 2; }
        std::vector<char> buf;
        buf.reserve(1 << 20);
        char tmp[512];
        const double m = (double)db_residues.load();
        const double ln2 = std::log(2.0);
        for (size_t q = 0; q < nq; ++q) {
            auto &r = results[q];
            std::sort(r.begin(), r.end(), [](const HitRec &a, const HitRec &b) {
                if (a.score != b.score) return a.score > b.score;
                return a.tid < b.tid;
            });
            size_t emitted = 0;
            for (size_t i = 0; i < r.size(); ++i) {
                double bits = (P.lambda * r[i].score - P.logK) / ln2;
                if (bits < P.min_bits && emitted > 0) break;
                if (emitted >= (size_t)P.maxhits) break;
                const char *tname = name_arena.data() + pair_name_off[r[i].tid];
                double ev = std::exp(-P.lambda * r[i].score) * P.lambda * m *
                            (double)queries[q].size();
                if (ev < 1e-300) ev = 1e-300;
                int n = snprintf(tmp, sizeof tmp, "%s\t%s\t%.3g\t%.2f\n", qnames[q].c_str(),
                                 tname, ev, bits);
                buf.insert(buf.end(), tmp, tmp + n);
                ++emitted;
                if (buf.size() > (1u << 20)) {
                    fwrite(buf.data(), 1, buf.size(), out);
                    buf.clear();
                }
            }
        }
        if (!buf.empty()) fwrite(buf.data(), 1, buf.size(), out);
        fclose(out);
    }
    return 0;
}
