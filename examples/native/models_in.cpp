// The finished models inside the program: read once, kept for good.
#include "dress.h"
#include "models.gen.h"
#include "models.h"

static_assert(kModelBytes[4] == models::kFileVersion, "models.gen.h is of an older format: bake it again (models_bake) or clear D3_MODELS_H");

namespace app {
const models::Library* modelLibrary() {
    static models::Library l;
    static const bool ok = models::load(l, kModelBytes, kModelSize);
    return ok ? &l : nullptr;
}
}  // namespace app
