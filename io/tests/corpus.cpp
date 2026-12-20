/**
 * @file corpus.cpp
 * @brief Offline validation of the external CARA CDM corpus without copying messages.
 * @author Watson
 */
#include <conjkit/io/transport.hpp>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iterator>
#include <set>

/// @brief Validate every CDM in the supplied directory.
/// @param argc Argument count including executable name.
/// @param argv Directory containing the 53 external CDM files.
/// @return Zero only for 53 distinct valid messages with complete metadata.
int main(int argc, char** argv) {
    if (argc != 2) return 2;
    using namespace std::chrono;
    constexpr std::array offsets{conjkit::io::Offset{2020y / January / 1, 37s}};
    const conjkit::io::OffsetTable table{offsets, 2025y / January / 1};
    std::size_t files = 0, prepared = 0, signed_fields = 0;
    std::set<std::string> ids;
    for (auto& item : std::filesystem::directory_iterator(argv[1])) {
        if (item.path().extension() != ".cdm") continue;
        ++files;
        std::ifstream input(item.path(), std::ios::binary);
        std::string bytes{std::istreambuf_iterator<char>{input}, {}};
        auto product = conjkit::io::parse_provider_cdm_kvn(bytes);
        if (!product) {
            std::cerr << product.error().line << " " << product.error().reason << '\n';
            continue;
        }
        if (product->raw != bytes || !product->hbr_m || !product->screening_option ||
            !product->pc || !product->header.message_id)
            return 3;
        auto epoch = resolve(product->tca, table);
        if (!epoch || !resolve(product->header.creation_date, table)) return 4;
        for (auto& o : product->objects) {
            if (!o.density || !o.covariance_si || !o.covariance_scale || !o.exclusion_radius_m)
                return 5;
            if (inertial_cartesian(o, *epoch)) ++prepared;
            for (auto& ext : o.extensions)
                signed_fields += ext.negative_estimate;
        }
        ids.insert(*product->header.message_id);
    }
    std::cout << ids.size() << " distinct valid messages in " << files << " files\n";
    std::cout << prepared << " prepared objects, " << signed_fields << " negative estimates\n";
    return files == 53 && ids.size() == files && prepared == 106 && signed_fields == 2 ? 0 : 1;
}
