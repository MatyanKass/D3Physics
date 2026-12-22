#include "flux_impl.h"
namespace d3::phys::dim3 {
int64_t Flux::Data::soundWork(int64_t) { return 0; }
void Flux::Data::restartSound() {}
void Flux::setListener(const DVec3&) {}
void Flux::clearListener() {}
SoundPath Flux::soundPath(const DVec3&) const { return {}; }
RoomSound Flux::room() const { return {}; }
void Flux::setListener3D(const Point3D&) {}
SoundArrival3D Flux::soundPath3D(const Point3D&) const { return {}; }
}
