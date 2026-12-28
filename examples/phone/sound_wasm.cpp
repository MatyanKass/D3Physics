// The sound of examples/native as a small module of its own for the audio thread of the browser: see `class Sound` in
// index.html. Scene and events come as the plain memory that demo_sound() and demo_sound_events() give.
#include "../native/sound.cpp"
#include "../native/sound_mix.cpp"
#include "../native/sound_engine.cpp"
#include "../native/sound_modal.cpp"

#define EX(name) extern "C" __attribute__((export_name(#name)))
namespace {
std::unique_ptr<app::Synth> synth;
d3sound::Scene scene; d3sound::Event events[64]; d3sound::Ears ears;
float out[2 * 4096];
}
EX(sound_open) void sound_open(float rate) { synth = std::make_unique<app::Synth>(rate); }
EX(sound_scene) void* sound_scene() { return &scene; }
EX(sound_events) void* sound_events() { return events; }
EX(sound_ears) void* sound_ears() { return &ears; }
EX(sound_hear) void sound_hear(int n) { synth->hear(scene, events, n < 64 ? n : 64, ears); }
EX(sound_render) float* sound_render(int frames) { synth->render(out, frames < 4096 ? frames : 4096, 2); return out; }
