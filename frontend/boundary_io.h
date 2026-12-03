#pragma once

// Boundary serialization and owner-side CSV loading only. ABY3 matrix/runtime
// types and string_codec.h are supplied by feddb_runtime.h before this header.
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace feddb_codegen {
using Plain = std::vector<i64Matrix>;
using Shared = std::vector<si64Matrix>;

template <typename T> void write_binary(std::ostream& file, const T& value) {
    file.write(reinterpret_cast<const char*>(&value), sizeof(value));
}
template <typename T> T read_binary(std::istream& file) {
    T value;
    file.read(reinterpret_cast<char*>(&value), sizeof(value));
    return value;
}

inline void broadcast(int role, int owner, i64Matrix& matrix, Sh3Runtime& runtime) {
    if (role == owner) {
        large_data_sending(role, matrix, runtime, true);
        large_data_sending(role, matrix, runtime, false);
    } else if (role == (owner + 1) % 3) {
        large_data_receiving(role, matrix, runtime, true);
    } else {
        large_data_receiving(role, matrix, runtime, false);
    }
}

// A readiness exchange on the already established channels. No role enters
// compute while another is reading files, or writes while another computes.
inline void synchronize(int role, Sh3Runtime& runtime) {
    i64Matrix ready(1, 1);
    ready(0, 0) = 1;
    for (int owner = 0; owner < 3; ++owner) broadcast(role, owner, ready, runtime);
}

// Only the owner reads a plaintext boundary; other roles receive its shape.
inline Plain load_plain(const std::string& path, const std::vector<std::string>& types, int role, int owner,
                 Sh3Runtime& runtime, char delimiter,
                 pii_feddb_runtime::StringDictionary& dictionary) {
    const auto count = types.size();
    Plain columns(count);
    i64Matrix shape(1, 1);
    shape(0, 0) = 0;
    if (role == owner) {
        std::ifstream file(path);
        if (!file) throw std::runtime_error("Cannot read plaintext input: " + path);
        std::vector<std::vector<i64>> rows;
        std::vector<std::string> cells;
        while (pii_feddb_runtime::csv_row(file, delimiter, cells)) {
            if (cells.size() != count)
                throw std::runtime_error("CSV schema mismatch: " + path);
            std::vector<i64> row;
            for (std::size_t c = 0; c < count; ++c) {
                if (types[c] == "string") {
                    const auto value = pii_feddb_runtime::decode_string(cells[c], dictionary);
                    if (const auto text = std::get_if<std::string>(&value))
                        row.push_back(dictionary.remember(*text));
                    else row.push_back(std::get<pii_feddb_runtime::StringHash>(value).value);
                } else {
                    std::size_t consumed = 0;
                    const auto value = std::stoll(cells[c], &consumed);
                    if (consumed != cells[c].size())
                        throw std::runtime_error("ABY3 requires integer CSV cells: " + path);
                    row.push_back(value);
                }
            }
            rows.push_back(std::move(row));
        }
        shape(0, 0) = rows.size();
        for (std::size_t c = 0; c < count; ++c) {
            columns[c].resize(rows.size(), 1);
            for (std::size_t r = 0; r < rows.size(); ++r) columns[c](r, 0) = rows[r][c];
        }
    }
    broadcast(role, owner, shape, runtime);
    if (role != owner)
        for (auto& column : columns) column.resize(shape(0, 0), 1);
    return columns;
}

inline void save_plain(const std::string& path, const Plain& columns, const std::vector<std::string>& types,
                char delimiter, bool query_result,
                pii_feddb_runtime::StringDictionary& dictionary) {
    std::filesystem::create_directories(std::filesystem::path(path).parent_path());
    std::ofstream file(path);
    file.exceptions(std::ios::failbit | std::ios::badbit);
    for (i64 row = 0; row < columns.front().rows(); ++row) {
        for (std::size_t col = 0; col < columns.size(); ++col) {
            if (col) file << delimiter;
            if (types[col] == "string") {
                const auto hash = columns[col](row, 0);
                std::string value;
                if (query_result) {
                    const auto decoded = dictionary.lookup(hash);
                    if (!decoded) throw std::runtime_error(
                        "Cannot restore string result: recipient's local dictionary has no matching value");
                    value = *decoded;
                } else {
                    value = pii_feddb_runtime::encode_string(pii_feddb_runtime::StringHash{hash});
                }
                pii_feddb_runtime::write_csv_field(file, value, delimiter);
            } else file << columns[col](row, 0);
        }
        file << '\n';
    }
}

// Only the requested recipient reconstructs; all other roles participate in
// the upstream library's targeted reveal protocol without receiving plaintext.
inline Plain open(int role, int recipient, const Shared& input, Sh3Encryptor& enc,
                  Sh3Runtime& runtime) {
    Plain output(input.size());
    for (std::size_t c = 0; c < input.size(); ++c) {
        if (input[c].rows() == 0) {
            output[c].resize(0, 1);
            continue;
        }
        if (role == recipient) {
            output[c].resize(input[c].rows(), 1);
            enc.reveal(runtime, input[c], output[c]).get();
        } else {
            enc.reveal(runtime, static_cast<std::uint64_t>(recipient), input[c]).get();
        }
    }
    return output;
}
} // namespace feddb_codegen
