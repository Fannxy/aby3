#pragma once

#include <cstdlib>
#include <filesystem>
#include <string>

namespace pii_feddb_runtime {

// dispatch.sh maps the generation checkout to the server checkout. Compare
// path components so a checkout such as /work/db never matches /work/db-old.
// Paths outside that tree retain their configured absolute locations.
inline std::string runtime_path(const std::string& configured) {
    const auto from = std::getenv("PII_FEDDB_PATH_FROM");
    const auto to = std::getenv("PII_FEDDB_PATH_TO");
    if (!from || !*from || !to || !*to) return configured;

    const auto path = std::filesystem::path(configured).lexically_normal();
    const auto root = std::filesystem::path(from).lexically_normal();
    auto part = path.begin();
    for (auto prefix = root.begin(); prefix != root.end(); ++prefix, ++part) {
        if (part == path.end() || *part != *prefix) return configured;
    }
    auto result = std::filesystem::path(to);
    for (; part != path.end(); ++part) result /= *part;
    return result.lexically_normal().string();
}

} // namespace pii_feddb_runtime
