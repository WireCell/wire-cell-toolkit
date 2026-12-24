// A small npz reader for the check programs of the mlpr port (pr_ml doc 109).  WireCellUtil/cnpy.h reads the members one after another
// from their local headers and fails on files whose sizes stand only in the zip directory (numpy's zip64 form, data descriptors); this one
// goes by the directory.  Members are loaded when asked for.  Little-endian arrays only.
#ifndef WIRECELLCLUS_TEST_MLPR_NPZ
#define WIRECELLCLUS_TEST_MLPR_NPZ

#include <zlib.h>

#include <cstdint>
#include <cstring>
#include <fstream>
#include <iterator>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace mlpr_npz {

    struct Array {
        std::string descr;    // for example "<f4"
        std::vector<size_t> shape;
        std::vector<char> bytes;
        size_t word() const { return std::stoul(descr.substr(2)); }
    };

    class File {
      public:
        explicit File(const std::string& name)
          : m_name(name)
        {
            std::ifstream f(name, std::ios::binary);
            if (!f) throw std::runtime_error("cannot open " + name);
            m_b.assign(std::istreambuf_iterator<char>(f), {});
            size_t e = m_b.size();
            for (e = m_b.size() < 22 ? 0 : m_b.size() - 22; e > 0 && u32(e) != 0x06054b50; --e) {}
            if (m_b.size() < 22 || u32(e) != 0x06054b50) fail("no zip directory");
            uint64_t n = u16(e + 10), at = u32(e + 16);
            if ((n == 0xffff || at == 0xffffffff) && e >= 20 && u32(e - 20) == 0x07064b50) {
                const uint64_t z = u64(e - 20 + 8);
                n = u64(z + 32);
                at = u64(z + 48);
            }
            for (uint64_t k = 0; k < n; ++k) {
                if (u32(at) != 0x02014b50) fail("bad zip directory");
                Entry t;
                t.method = u16(at + 10);
                t.crc = u32(at + 16);
                t.packed = u32(at + 20);
                t.size = u32(at + 24);
                const size_t ln = u16(at + 28), lx = u16(at + 30), lc = u16(at + 32);
                t.local = u32(at + 42);
                need(at + 46, ln + lx);
                std::string nm(&m_b[at + 46], ln);
                for (size_t x = at + 46 + ln; x + 4 <= at + 46 + ln + lx; x += 4 + u16(x + 2)) {
                    if (u16(x) != 1) continue;    // zip64: only those that are full in the entry, in this order
                    size_t p = x + 4;
                    for (uint64_t* v : {&t.size, &t.packed, &t.local}) {
                        if (*v == 0xffffffff) {
                            *v = u64(p);
                            p += 8;
                        }
                    }
                }
                if (nm.size() > 4 && nm.substr(nm.size() - 4) == ".npy") nm.resize(nm.size() - 4);
                m_dir[nm] = t;
                at += 46 + ln + lx + lc;
            }
        }
        bool has(const std::string& k) const { return m_dir.count(k); }

        Array load(const std::string& k) const
        {
            const auto it = m_dir.find(k);
            if (it == m_dir.end()) fail("no member " + k);
            const Entry& t = it->second;
            if (u32(t.local) != 0x04034b50) fail(k + ": bad local header");
            const size_t at = t.local + 30 + u16(t.local + 26) + u16(t.local + 28);
            need(at, t.packed);
            std::vector<char> raw(t.size);
            if (t.method == 0) {
                if (t.size != t.packed) fail(k + ": sizes differ");
                if (t.size) std::memcpy(raw.data(), &m_b[at], t.size);
            }
            else if (t.method == 8) {
                z_stream s{};
                if (inflateInit2(&s, -MAX_WBITS) != Z_OK) fail(k + ": inflate");
                s.next_in = reinterpret_cast<Bytef*>(const_cast<char*>(&m_b[at]));
                s.avail_in = t.packed;
                s.next_out = reinterpret_cast<Bytef*>(raw.data());
                s.avail_out = t.size;
                const int r = inflate(&s, Z_FINISH);
                inflateEnd(&s);
                if (r != Z_STREAM_END || s.total_out != t.size) fail(k + ": inflate");
            }
            else {
                fail(k + ": unknown compression");
            }
            if (crc32(0, reinterpret_cast<const Bytef*>(raw.data()), raw.size()) != t.crc) fail(k + ": checksum");
            return npy(k, raw);
        }

        /// The values as T; the stored type must have T's size and kind ("f", "i", "u", "b").
        template <class T>
        std::vector<T> get(const std::string& k, std::vector<size_t>* shape = nullptr) const
        {
            const Array a = load(k);
            if (a.word() != sizeof(T)) fail(k + ": " + a.descr);
            std::vector<T> v(a.bytes.size() / sizeof(T));
            if (!v.empty()) std::memcpy(v.data(), a.bytes.data(), a.bytes.size());
            if (shape) *shape = a.shape;
            return v;
        }
        /// Any whole-number or bool array as int64.
        std::vector<int64_t> ints(const std::string& k) const
        {
            const Array a = load(k);
            const char kind = a.descr[1];
            const size_t w = a.word(), n = a.bytes.size() / w;
            if (kind != 'i' && kind != 'u' && kind != 'b') fail(k + ": " + a.descr);
            std::vector<int64_t> v(n);
            for (size_t i = 0; i < n; ++i) {
                uint64_t u = 0;
                std::memcpy(&u, &a.bytes[i * w], w);
                if (kind == 'i' && w < 8 && (u >> (8 * w - 1))) u |= ~uint64_t(0) << (8 * w);
                v[i] = static_cast<int64_t>(u);
            }
            return v;
        }

      private:
        struct Entry {
            int method{0};
            uint32_t crc{0};
            uint64_t packed{0}, size{0}, local{0};
        };
        std::string m_name;
        std::vector<char> m_b;
        std::map<std::string, Entry> m_dir;

        [[noreturn]] void fail(const std::string& why) const { throw std::runtime_error(m_name + ": " + why); }
        void need(uint64_t at, uint64_t n) const
        {
            if (at + n > m_b.size()) fail("file too short");
        }
        template <class T>
        T num(uint64_t at) const
        {
            need(at, sizeof(T));
            T v;
            std::memcpy(&v, &m_b[at], sizeof(T));
            return v;
        }
        uint16_t u16(uint64_t at) const { return num<uint16_t>(at); }
        uint32_t u32(uint64_t at) const { return num<uint32_t>(at); }
        uint64_t u64(uint64_t at) const { return num<uint64_t>(at); }

        Array npy(const std::string& k, const std::vector<char>& raw) const
        {
            if (raw.size() < 12 || std::memcmp(raw.data(), "\x93NUMPY", 6) != 0) fail(k + ": not npy");
            uint32_t len = 0;
            const size_t head = raw[6] == 1 ? 10 : 12;
            std::memcpy(&len, &raw[8], raw[6] == 1 ? 2 : 4);
            if (head + len > raw.size()) fail(k + ": npy header");
            const std::string h(&raw[head], len);
            Array a;
            size_t p = h.find("'descr'");
            p = h.find('\'', h.find(':', p));
            a.descr = h.substr(p + 1, h.find('\'', p + 1) - p - 1);
            const bool byrow = h.find("'fortran_order': False") != std::string::npos;
            p = h.find('(', h.find("'shape'"));
            size_t count = 1;
            for (size_t q = p + 1; q < h.size() && h[q] != ')';) {
                if (h[q] >= '0' && h[q] <= '9') {
                    size_t used = 0;
                    a.shape.push_back(std::stoul(h.substr(q), &used));
                    count *= a.shape.back();
                    q += used;
                }
                else {
                    ++q;
                }
            }
            if (a.descr.size() < 3 || a.descr[0] == '>') fail(k + ": type " + a.descr);
            if (!byrow && a.shape.size() > 1) fail(k + ": column by column");
            a.bytes.assign(raw.begin() + head + len, raw.end());
            if (a.bytes.size() != count * a.word()) fail(k + ": size");
            return a;
        }
    };
}  // namespace mlpr_npz

#endif
