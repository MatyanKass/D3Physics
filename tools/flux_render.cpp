// Renders the test rooms with Flux and with the reference path tracer side by side and prints errors.
//   tools/build3d.sh tools/flux_render.cpp            quick (all rooms, small)
//   build/3d/flux_render.out [room] [width] [samples] [output directory]
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>

#include "flux_ref.h"

using namespace fluxref;

int main(int argc, char** argv) {
    const char* only = argc > 1 ? argv[1] : "all";
    const int W = argc > 2 ? std::atoi(argv[2]) : 160, H = W * 5 / 8, samples = argc > 3 ? std::atoi(argv[3]) : 64;
    const std::string dir = argc > 4 ? argv[4] : "";
    for (const Scene& s : {makeRoom(), makeWindow(), makeCorridor(), makeStreet()}) {
        if (std::strcmp(only, "all") != 0 && s.name != only) continue;
        World w; Flux f;
        f.params.cellSize = s.cell; f.params.levels = s.levels;
        if (const char* e = std::getenv("FLUX_CELLS")) f.params.cells = std::atoi(e);
        if (const char* e = std::getenv("FLUX_CELL")) f.params.cellSize = float(std::atof(e));
        if (const char* e = std::getenv("FLUX_DIRECTIONS")) f.params.directions = std::atoi(e);
        s.fill(w, f);
        const auto t0 = std::chrono::steady_clock::now();
        const char* cy = std::getenv("FLUX_CYCLES");
        f.settle(w, s.eye, cy ? std::atoi(cy) : 16);
        const double ms = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
        const Tracer t(s);
        const std::vector<Pixel> px = look(t, W, H);
        std::vector<Radiant> refD(px.size()), refI(px.size()), ourD(px.size()), ourI(px.size());
        // FLUX_CACHE=directory keeps the slow reference between runs
        const char* cache = std::getenv("FLUX_CACHE");
        const std::string file = cache ? std::string(cache) + "/ref_" + s.name + "_" + std::to_string(W) + "_" + std::to_string(samples) + ".bin" : "";
        bool ready = false;
        if (cache) if (std::FILE* c = std::fopen(file.c_str(), "rb")) {
            ready = std::fread(refD.data(), sizeof(Radiant), refD.size(), c) == refD.size() && std::fread(refI.data(), sizeof(Radiant), refI.size(), c) == refI.size();
            std::fclose(c);
        }
        auto run = [&](int part, int parts) {
            for (size_t i = size_t(part); i < px.size(); i += size_t(parts)) {
                if (!px[i].hit) continue;
                refD[i] = t.direct(px[i].p, px[i].n);
                refI[i] = t.indirect(px[i].p, px[i].n, samples, 24, i + 1);
            }
        };
        if (!ready) {
            std::thread a(run, 0, 2); run(1, 2); a.join();
            if (cache) if (std::FILE* c = std::fopen(file.c_str(), "wb")) { std::fwrite(refD.data(), sizeof(Radiant), refD.size(), c); std::fwrite(refI.data(), sizeof(Radiant), refI.size(), c); std::fclose(c); }
        }
        for (size_t i = 0; i < px.size(); ++i) if (px[i].hit) { ourD[i] = f.direct(px[i].p, px[i].n); ourI[i] = f.indirect(px[i].p, px[i].n); }
        d3::Image img(W * 2 + 4, H * 2 + 4, {255, 255, 255, 255});
        double sumD = 0, errD = 0, sumI = 0, errI = 0, errAll = 0, sumAll = 0, bias = 0, wrong = 0;
        int count = 0;
        // the indirect reference is noisy: compare means of 4 x 4 pixels of one surface
        for (size_t i = 0; i < px.size(); ++i) {
            const int x = int(i) % W, y = int(i) / W;
            auto put = [&](int ox, int oy, Radiant v) {
                auto c = [&](float q) { return uint8_t(255 * std::pow(std::min(1.0f, 1 - std::exp(-q * s.exposure)), 1 / 2.2f)); };
                img.set(ox + x, oy + y, {c(v.r), c(v.g), c(v.b), 255});
            };
            Radiant r, o, ri, oi;
            if (px[i].hit) {
                const FluxMaterial& m = s.materials[size_t(s.items[size_t(px[i].item)].material)];
                r = px[i].glass * (m.emission + m.albedo * (refD[i] + refI[i])); o = px[i].glass * (m.emission + m.albedo * (ourD[i] + ourI[i]));
                ri = refI[i]; oi = ourI[i];
                const double ld = lux(refD[i]) - lux(ourD[i]);
                sumD += lux(refD[i]); errD += ld * ld;
                wrong += std::fabs(ld) > 0.25 * (lux(refD[i]) + lux(ourD[i])) + 1e-3 ? 1 : 0;
                ++count;
                bool block = x % 4 == 0 && y % 4 == 0 && x + 3 < W && y + 3 < H;
                Radiant br, bo;
                for (int k = 0; k < 16 && block; ++k) {
                    const size_t q = i + size_t(k & 3) + size_t(k >> 2) * size_t(W);
                    block = px[q].hit && px[q].item == px[i].item && dot(px[q].n, px[i].n) > 0.9f;
                    if (block) { br = br + refI[q]; bo = bo + ourI[q]; }
                }
                if (block) { const double l = double(lux(br) - lux(bo)) / 16, m0 = double(lux(br)) / 16; sumI += m0; errI += l * l; bias -= l; sumAll += 1; }
            } else { const Radiant v = t.skyAt(px[i].d) * 3.14159f; r = o = px[i].glass * v; }
            put(0, 0, r); put(W + 4, 0, o); put(0, H + 4, ri * 2); put(W + 4, H + 4, oi * 2);
        }
        (void)errAll;
        const double mD = sumD / count, mI = sumI / sumAll;
        std::printf("%-9s direct: mean %8.2f lx, rms error %5.1f %%, %4.2f %% of pixels off | indirect: mean %8.2f lx, rms error %5.1f %%, bias %+5.1f %% | settle %6.1f ms, %d surfels, %d probes, %.1f MB\n", s.name.c_str(), mD,
                    100 * std::sqrt(errD / count) / mD, 100 * wrong / count, mI, 100 * std::sqrt(errI / sumAll) / mI, 100 * bias / sumAll / mI, ms, f.stats().surfels, f.stats().probes, double(f.memoryBytes()) / 1048576);
        for (int l = 0; l < f.params.levels && l < 2; ++l) { const EnergyBooks b = f.books(l); std::printf("   level %d books, green W: emitted %.3f absorbed %.3f escaped %.3f\n", l, double(b.emitted.g), double(b.absorbed.g), double(b.escaped.g)); }
        if (!dir.empty()) img.savePng(dir + "/flux_" + s.name + ".png");
    }
    return 0;
}
