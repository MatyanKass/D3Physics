// The finished models inside the program: read once, kept for good.
#include "dress.h"
#include "models.gen.h"
#include "models.h"

namespace app {
const models::Library* modelLibrary() {
    static models::Library l;
    static const bool ok = models::load(l, kModelBytes, kModelSize);
    return ok ? &l : nullptr;
}
}  // namespace app
