#pragma once

#include <array>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <map>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <variant>
#include <vector>

namespace pii_feddb_runtime {

// SCQL's SHA256 fingerprint on little-endian hosts, made byte-order explicit:
// the first eight digest bytes form a little-endian word, then drop one bit.
inline int64_t hash_string(const std::string& text) {
    constexpr std::array<uint32_t, 64> constants{
        0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
        0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
        0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,
        0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
        0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,
        0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
        0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,
        0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2};
    std::array<uint32_t, 8> state{0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,
                                 0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19};
    const auto rotate = [](uint32_t x, unsigned n) { return (x >> n) | (x << (32 - n)); };
    std::vector<uint8_t> bytes(text.begin(), text.end());
    const uint64_t bits = uint64_t(bytes.size()) * 8;
    bytes.push_back(0x80);
    while (bytes.size() % 64 != 56) bytes.push_back(0);
    for (int i = 7; i >= 0; --i) bytes.push_back(uint8_t(bits >> (8 * i)));
    for (std::size_t offset = 0; offset < bytes.size(); offset += 64) {
        std::array<uint32_t, 64> words{};
        for (std::size_t i = 0; i < 16; ++i)
            for (std::size_t j = 0; j < 4; ++j) words[i] = (words[i] << 8) | bytes[offset + 4 * i + j];
        for (std::size_t i = 16; i < 64; ++i) {
            const auto x = words[i - 15], y = words[i - 2];
            const auto s0 = rotate(x, 7) ^ rotate(x, 18) ^ (x >> 3);
            const auto s1 = rotate(y, 17) ^ rotate(y, 19) ^ (y >> 10);
            words[i] = words[i - 16] + s0 + words[i - 7] + s1;
        }
        auto a = state[0], b = state[1], c = state[2], d = state[3];
        auto e = state[4], f = state[5], g = state[6], h = state[7];
        for (std::size_t i = 0; i < 64; ++i) {
            const auto s1 = rotate(e, 6) ^ rotate(e, 11) ^ rotate(e, 25);
            const auto choice = (e & f) ^ (~e & g);
            const auto t1 = h + s1 + choice + constants[i] + words[i];
            const auto s0 = rotate(a, 2) ^ rotate(a, 13) ^ rotate(a, 22);
            const auto majority = (a & b) ^ (a & c) ^ (b & c);
            const auto t2 = s0 + majority;
            h = g; g = f; f = e; e = d + t1; d = c; c = b; b = a; a = t1 + t2;
        }
        state[0] += a; state[1] += b; state[2] += c; state[3] += d;
        state[4] += e; state[5] += f; state[6] += g; state[7] += h;
    }
    uint64_t fingerprint = 0;
    for (unsigned i = 0; i < 8; ++i)
        fingerprint |= uint64_t(uint8_t(state[i / 4] >> (8 * (3 - i % 4)))) << (8 * i);
    return int64_t(fingerprint >> 1);
}

struct StringHash {
    int64_t value;
    bool operator==(const StringHash& other) const { return value == other.value; }
    bool operator!=(const StringHash& other) const { return value != other.value; }
};
using StringValue = std::variant<std::string, StringHash>;

class StringDictionary {
public:
    explicit StringDictionary(std::string path = {}) : path_(std::move(path)) {
        if (path_.empty() || !std::filesystem::exists(path_)) return;
        std::ifstream file(path_, std::ios::binary);
        file.exceptions(std::ios::failbit | std::ios::badbit);
        if (read_word(file) != magic) throw std::runtime_error("Invalid string dictionary format");
        const auto count = read_word(file);
        for (uint64_t i = 0; i < count; ++i) {
            const auto hash = int64_t(read_word(file));
            const auto size = read_word(file);
            std::string value(size, '\0');
            file.read(value.data(), size);
            if (remember(value) != hash) throw std::runtime_error("String dictionary fingerprint mismatch");
        }
    }

    int64_t remember(const std::string& value) {
        const auto hash = hash_string(value);
        const auto [entry, inserted] = values_.emplace(hash, value);
        if (!inserted && entry->second != value)
            throw std::runtime_error("String fingerprint collision in local dictionary");
        return hash;
    }

    std::optional<std::string> lookup(int64_t hash) const {
        const auto found = values_.find(hash);
        if (found == values_.end()) return std::nullopt;
        return found->second;
    }

    void save() const {
        if (path_.empty() || values_.empty()) return;
        const auto parent = std::filesystem::path(path_).parent_path();
        std::filesystem::create_directories(parent);
        std::ofstream file(path_, std::ios::binary | std::ios::trunc);
        file.exceptions(std::ios::failbit | std::ios::badbit);
        // No dictionary bytes are written before private permissions are set.
        std::filesystem::permissions(path_, std::filesystem::perms::owner_read |
            std::filesystem::perms::owner_write, std::filesystem::perm_options::replace);
        write_word(file, magic);
        write_word(file, values_.size());
        for (const auto& [hash, value] : values_) {
            write_word(file, uint64_t(hash));
            write_word(file, value.size());
            file.write(value.data(), value.size());
        }
    }

private:
    static constexpr uint64_t magic = 0x5049494449430001ULL;
    static void write_word(std::ostream& out, uint64_t word) {
        for (int i = 0; i < 8; ++i) out.put(char(word >> (8 * i)));
    }
    static uint64_t read_word(std::istream& in) {
        uint64_t word = 0;
        for (int i = 0; i < 8; ++i) word |= uint64_t(uint8_t(in.get())) << (8 * i);
        return word;
    }
    std::string path_;
    std::map<int64_t, std::string> values_;
};

inline std::string encode_string(const std::string& value) { return "S" + value; }
inline std::string encode_string(StringHash value) { return "H" + std::to_string(value.value); }
inline StringValue decode_string(const std::string& field, StringDictionary& dictionary) {
    if (!field.empty() && field[0] == 'S') {
        auto value = field.substr(1);
        dictionary.remember(value);
        return value;
    }
    if (!field.empty() && field[0] == 'H') {
        std::size_t consumed = 0;
        const auto value = std::stoll(field.substr(1), &consumed);
        if (value < 0 || consumed != field.size() - 1)
            throw std::runtime_error("Invalid string fingerprint in boundary CSV");
        if (const auto text = dictionary.lookup(value)) return *text;
        return StringHash{value};
    }
    throw std::runtime_error("String boundary CSV requires an S/H representation tag");
}

inline bool csv_row(std::istream& stream, char delimiter, std::vector<std::string>& fields) {
    fields.clear();
    std::string field;
    bool quoted = false, touched = false;
    char c;
    while (stream.get(c)) {
        touched = true;
        if (quoted) {
            if (c == '"') {
                if (stream.peek() == '"') { stream.get(c); field += '"'; }
                else quoted = false;
            } else field += c;
        } else if (c == '"' && field.empty()) quoted = true;
        else if (c == delimiter) { fields.push_back(field); field.clear(); }
        else if (c == '\n') { fields.push_back(field); return true; }
        else if (c == '\r' && stream.peek() == '\n') {
            stream.get(c); fields.push_back(field); return true;
        } else field += c;
    }
    if (quoted) throw std::runtime_error("Unterminated quoted CSV field");
    if (touched) fields.push_back(field);
    return touched;
}

inline void write_csv_field(std::ostream& file, const std::string& value, char delimiter) {
    if (!value.empty() && value.find_first_of(std::string{delimiter} + "\"\r\n") == std::string::npos) file << value;
    else {
        file << '"';
        for (const auto c : value) { if (c == '"') file << '"'; file << c; }
        file << '"';
    }
}

} // namespace pii_feddb_runtime
