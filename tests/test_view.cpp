// The built-in view: checksums, PNG structure, and that pictures show what the engine holds.
#include "check.h"
#include "d3/physics/view.h"

using namespace d3;
using namespace d3::phys;

int main() {
    const uint8_t digits[] = {'1', '2', '3', '4', '5', '6', '7', '8', '9'};
    CHECK(crc32(digits, 9) == 0xCBF43926u, "CRC-32 check value: %08x", crc32(digits, 9));
    const uint8_t wiki[] = {'W', 'i', 'k', 'i', 'p', 'e', 'd', 'i', 'a'};
    CHECK(adler32(wiki, 9) == 0x11E60398u, "Adler-32 check value: %08x", adler32(wiki, 9));

    Image img(300, 200, {1, 2, 3, 255});
    img.fillRect(10, 10, 19, 19, {255, 0, 0, 255});
    std::vector<uint8_t> png = img.encodePng();
    const uint8_t sig[8] = {0x89, 'P', 'N', 'G', 0x0D, 0x0A, 0x1A, 0x0A};
    bool sigOk = true;
    for (int i = 0; i < 8; ++i) sigOk = sigOk && png[size_t(i)] == sig[i];
    CHECK(sigOk && png[12] == 'I' && png[13] == 'H' && png[19] == 0x2C && png[23] == 200 && png[24] == 8 && png[25] == 6, "PNG header");
    // 300 x 200 RGBA = 240200 raw bytes -> 4 stored blocks of 5 bytes overhead each
    size_t raw = 200 * (300 * 4 + 1);
    CHECK(png.size() == 8 + (12 + 13) + (12 + 2 + raw + 4 * 5 + 4) + 12, "PNG size %zu", png.size());
    CHECK(png[png.size() - 8] == 'I' && png[png.size() - 7] == 'E', "PNG end chunk");

    cells::CellWorld w(20, 10); w.addStandardMaterials();
    int sand = w.findMaterial("sand");
    w.set(3, 0, sand);
    Image cellsImg = view::renderCells(w, 4);
    Color c = cellsImg.get(3 * 4 + 1, (10 - 1 - 0) * 4 + 1), want = fromArgb(w.material(sand).color);
    CHECK(cellsImg.width() == 80 && cellsImg.height() == 40 && c.r == want.r && c.g == want.g && c.b == want.b, "cell picture: sand cell is drawn as (%d, %d, %d)", c.r, c.g, c.b);
    w.setTemperature(10, 5, 1200.0f);
    Image heat = view::renderCells(w, 4, view::CellMode::Temperature);
    CHECK(heat.get(10 * 4 + 1, 4 * 4 + 1).r > 200 && heat.get(4, 4).r == 0, "heat map does not show the hot cell");
    Image obl = view::renderCellsOblique(w, 4, 6);
    CHECK(obl.width() == 86 && obl.height() == 46, "oblique picture size %d x %d", obl.width(), obl.height());

    d2::World world;
    d2::BodyDef bd; bd.type = d2::BodyType::Static;
    world.addBox(world.createBody(bd), 1, 1);
    view::Camera2D cam; cam.width = 200; cam.height = 100; cam.pixelsPerMeter = 20;
    Image wi = view::renderWorld(world, cam);
    CHECK(wi.get(100, 50).r == 110 && wi.get(5, 5).r == 18, "body picture: centre (%d), corner (%d)", wi.get(100, 50).r, wi.get(5, 5).r);
    return finish("view");
}
