#pragma once

// Project-owned glue: boundary serialization, mixed-column layout and local
// data movement only. Cryptographic operators live in third_party/aby3;
// generated operator templates call those library interfaces.
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <variant>
#include <vector>
#include "string_codec.h"
#include "cryptoTools/Common/CLP.h"
#include "aby3-Feddb-Core/feddb.h"
#include "aby3-Feddb-Core/utils.h"
#include "aby3-Feddb-Core/genperm.h"
#include "aby3-RTR/BuildingBlocks.h"

using namespace oc;
using namespace aby3;
#include "boundary_io.h"

// Like plantest/templates/aby3, an MPC relation can contain public i64Matrix
// columns and replicated si64Matrix columns. The vector preserves SQL order;
// its variant tag records representation, independently of disclosure policy.
namespace feddb_codegen {
using MixedColumn = std::variant<i64Matrix, si64Matrix>;
using Mixed = std::vector<MixedColumn>;

bool is_plain(const MixedColumn& column) {
    return std::holds_alternative<i64Matrix>(column);
}
i64 rows(const MixedColumn& column) {
    return std::visit([](const auto& matrix) { return i64(matrix.rows()); }, column);
}
Mixed mixed(const Plain& columns) { return Mixed(columns.begin(), columns.end()); }
Mixed mixed(const Shared& columns) { return Mixed(columns.begin(), columns.end()); }

i64Matrix plain_constant(i64 count, i64 value) {
    i64Matrix result(count, 1);
    for (i64 row = 0; row < count; ++row) result(row, 0) = value;
    return result;
}

// Pack a public column for the library's existing representation conversion.
si64Matrix as_shared(int role, const MixedColumn& column, Sh3Encryptor& enc,
                     Sh3Evaluator& eval, Sh3Runtime& runtime) {
    if (const auto secret = std::get_if<si64Matrix>(&column)) {
        return *secret;
    }
    if (rows(column) == 0) {
        return si64Matrix(0, 1);
    }
    std::vector<int> plain_positions{0}, secret_positions;
    Plain plain{std::get<i64Matrix>(column)};
    Shared secret, output;
    both2cipher(role, plain_positions, secret_positions, plain, secret,
                output, enc, eval, runtime);
    return output[0];
}
Shared share_all(int role, const Mixed& input, Sh3Encryptor& enc,
                 Sh3Evaluator& eval, Sh3Runtime& runtime) {
    Shared result;
    for (const auto& column : input) result.push_back(as_shared(role, column, enc, eval, runtime));
    return result;
}

Mixed close_mixed(int role, int owner, const Plain& input,
                  const std::vector<bool>& public_columns, Sh3Encryptor& enc,
                  Sh3Runtime& runtime) {
    Mixed output;
    for (std::size_t c = 0; c < input.size(); ++c) {
        if (public_columns[c]) {
            auto plain = input[c];
            // Only columns explicitly public to every participant are broadcast.
            if (plain.rows() != 0) broadcast(role, owner, plain, runtime);
            output.emplace_back(std::move(plain));
        } else {
            si64Matrix secret(input[c].rows(), 1);
            if (input[c].rows() != 0) {
                if (role == owner) enc.localIntMatrix(runtime, input[c], secret).get();
                else enc.remoteIntMatrix(runtime, secret).get();
            }
            output.emplace_back(std::move(secret));
        }
    }
    return output;
}

Plain open_mixed(int role, int recipient, const Mixed& input, Sh3Encryptor& enc, Sh3Runtime& runtime) {
    Plain output;
    for (const auto& column : input) {
        if (const auto plain = std::get_if<i64Matrix>(&column)) output.push_back(*plain);
        else output.push_back(open(role, recipient, {std::get<si64Matrix>(column)}, enc, runtime)[0]);
    }
    return output;
}

// Version 2 has a per-column representation tag. Public values are stored once
// on each role; secret values retain that role's two shares, never plaintext.
void save_mixed(const std::string& path, const Mixed& columns) {
    std::filesystem::create_directories(std::filesystem::path(path).parent_path());
    std::ofstream file(path, std::ios::binary);
    file.exceptions(std::ios::failbit | std::ios::badbit);
    write_binary<std::uint64_t>(file, 0x5049494d49580002ULL);
    write_binary<std::uint64_t>(file, columns.size());
    for (const auto& column : columns) {
        write_binary<std::uint8_t>(file, is_plain(column) ? 0 : 1);
        write_binary<std::uint64_t>(file, rows(column));
        if (const auto plain = std::get_if<i64Matrix>(&column)) {
            file.write(reinterpret_cast<const char*>(plain->data()), plain->rows() * sizeof(i64));
        } else {
            const auto& secret = std::get<si64Matrix>(column);
            for (int share = 0; share < 2; ++share)
                file.write(reinterpret_cast<const char*>(secret.mShares[share].data()),
                           secret.rows() * sizeof(i64));
        }
    }
}

Mixed load_mixed(const std::string& path, std::size_t expected_columns) {
    std::ifstream file(path, std::ios::binary);
    file.exceptions(std::ios::failbit | std::ios::badbit);
    const auto magic = read_binary<std::uint64_t>(file);
    const auto count = read_binary<std::uint64_t>(file);
    if (magic != 0x5049494d49580002ULL || count != expected_columns)
        throw std::runtime_error("Incompatible mixed ABY3 boundary: " + path);
    Mixed output;
    for (std::size_t c = 0; c < count; ++c) {
        const auto tag = read_binary<std::uint8_t>(file);
        const auto count_rows = read_binary<std::uint64_t>(file);
        if (tag == 0) {
            i64Matrix plain(count_rows, 1);
            file.read(reinterpret_cast<char*>(plain.data()), count_rows * sizeof(i64));
            output.emplace_back(std::move(plain));
        } else if (tag == 1) {
            si64Matrix secret(count_rows, 1);
            for (int share = 0; share < 2; ++share)
                file.read(reinterpret_cast<char*>(secret.mShares[share].data()), count_rows * sizeof(i64));
            output.emplace_back(std::move(secret));
        } else throw std::runtime_error("Invalid mixed ABY3 column tag: " + path);
    }
    return output;
}

// Public multiplication is ordinary ring arithmetic; a public factor scales
// each secret share locally. Only secret-by-secret multiplication needs MPC.
MixedColumn mixed_multiply(int role, const MixedColumn& left, const MixedColumn& right,
                           Sh3Encryptor& enc, Sh3Evaluator& eval, Sh3Runtime& runtime) {
    if (is_plain(left) && is_plain(right)) {
        const auto& a = std::get<i64Matrix>(left);
        const auto& b = std::get<i64Matrix>(right);
        i64Matrix result(a.rows(), 1);
        for (i64 row = 0; row < a.rows(); ++row)
            result(row, 0) = i64(std::uint64_t(a(row, 0)) * std::uint64_t(b(row, 0)));
        return result;
    }
    if (is_plain(left) || is_plain(right)) {
        const auto& plain = std::get<i64Matrix>(is_plain(left) ? left : right);
        auto result = std::get<si64Matrix>(is_plain(left) ? right : left);
        for (int share = 0; share < 2; ++share)
            for (i64 row = 0; row < plain.rows(); ++row)
                result.mShares[share](row, 0) = i64(std::uint64_t(result.mShares[share](row, 0)) *
                                                    std::uint64_t(plain(row, 0)));
        return result;
    }
    si64Matrix result(rows(left), 1);
    if (rows(left) != 0)
        cipher_mul(role, std::get<si64Matrix>(left), std::get<si64Matrix>(right), result, eval, enc, runtime);
    return result;
}

Mixed gather_mixed(const Mixed& input, const std::vector<i64>& positions) {
    Mixed output;
    for (const auto& column : input) {
        if (const auto plain = std::get_if<i64Matrix>(&column)) {
            i64Matrix selected(positions.size(), 1);
            for (std::size_t row = 0; row < positions.size(); ++row)
                selected(row, 0) = (*plain)(positions[row], 0);
            output.emplace_back(std::move(selected));
        } else {
            const auto& secret = std::get<si64Matrix>(column);
            si64Matrix selected(positions.size(), 1);
            for (int share = 0; share < 2; ++share)
                for (std::size_t row = 0; row < positions.size(); ++row)
                    selected.mShares[share](row, 0) = secret.mShares[share](positions[row], 0);
            output.emplace_back(std::move(selected));
        }
    }
    return output;
}

Mixed mixed_public_gather(int role, int owner, const Plain& indices,
                          const Mixed& payload, Sh3Runtime& runtime) {
    auto index = indices[0];
    if (index.rows() != 0) broadcast(role, owner, index, runtime);
    std::vector<i64> selected;
    for (i64 row = 0; row < index.rows(); ++row) selected.push_back(index(row, 0));
    return gather_mixed(payload, selected);
}

Mixed mixed_concat(int role, const std::vector<Mixed>& inputs, Sh3Encryptor& enc,
                   Sh3Evaluator& eval, Sh3Runtime& runtime) {
    i64 count = 0;
    for (const auto& input : inputs) count += rows(input[0]);
    Mixed result;
    for (std::size_t c = 0; c < inputs[0].size(); ++c) {
        const bool plain = std::all_of(inputs.begin(), inputs.end(), [c](const Mixed& input) {
            return is_plain(input[c]);
        });
        i64 offset = 0;
        if (plain) {
            i64Matrix merged(count, 1);
            for (const auto& input : inputs) {
                const auto& column = std::get<i64Matrix>(input[c]);
                for (i64 row = 0; row < column.rows(); ++row) merged(offset + row, 0) = column(row, 0);
                offset += column.rows();
            }
            result.emplace_back(std::move(merged));
        } else {
            si64Matrix merged(count, 1);
            for (const auto& input : inputs) {
                const auto column = as_shared(role, input[c], enc, eval, runtime);
                for (int share = 0; share < 2; ++share)
                    for (i64 row = 0; row < column.rows(); ++row)
                        merged.mShares[share](offset + row, 0) = column.mShares[share](row, 0);
                offset += column.rows();
            }
            result.emplace_back(std::move(merged));
        }
    }
    return result;
}

Mixed mixed_limit(const Mixed& input, i64 limit) {
    std::vector<i64> selected(std::min(rows(input[0]), limit));
    for (std::size_t row = 0; row < selected.size(); ++row) selected[row] = row;
    return gather_mixed(input, selected);
}

} // namespace feddb_codegen
