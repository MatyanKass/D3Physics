// Writes the finished models into one file that load() reads: models_bake OUT.bin [OUT.h]
// With a second name it also writes the bytes as a C++ array `kModelBytes`, to put them into the program.
#include <cstdio>

#include "models.h"

int main(int argc, char** argv) {
    if (argc < 2) { std::printf("models_bake OUT.bin [OUT.h]\n"); return 1; }
    const models::Library l = models::build();
    const std::vector<uint8_t> b = models::save(l);
    FILE* f = std::fopen(argv[1], "wb");
    if (!f || std::fwrite(b.data(), 1, b.size(), f) != b.size() || std::fclose(f) != 0) { std::printf("cannot write %s\n", argv[1]); return 1; }
    if (argc > 2) {
        f = std::fopen(argv[2], "w");
        if (!f) { std::printf("cannot write %s\n", argv[2]); return 1; }
        std::fprintf(f, "// made by models_bake\n#include <cstddef>\n#include <cstdint>\nalignas(4) inline constexpr uint8_t kModelBytes[] = {");
        for (size_t i = 0; i < b.size(); ++i) std::fprintf(f, i % 32 ? "%d," : "\n%d,", b[i]);
        std::fprintf(f, "\n};\ninline constexpr size_t kModelSize = sizeof kModelBytes;\n");
        std::fclose(f);
    }
    for (const models::Model& m : l.models) {
        std::printf("%-16s", m.name.c_str());
        for (const models::Part& p : m.parts) { std::printf(" %s", p.name.c_str()); for (const models::Lod& d : p.lods) std::printf(" %u", d.triangles()); }
        std::printf("\n");
    }
    std::printf("%zu bytes\n", b.size());
    return 0;
}
