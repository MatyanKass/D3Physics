// ALSA, loaded at run time: a system without it is only silent.
#include <dlfcn.h>

#include <atomic>
#include <thread>

#include "sound.h"

namespace app {
namespace {
class AlsaSpeaker final : public Speaker {
public:
    explicit AlsaSpeaker(Synth& s) : s_(s) {
        void* l = dlopen("libasound.so.2", RTLD_NOW);
        if (!l) return;
        auto open = reinterpret_cast<int (*)(void**, const char*, int, int)>(dlsym(l, "snd_pcm_open"));
        auto params = reinterpret_cast<int (*)(void*, int, int, unsigned, unsigned, int, unsigned)>(dlsym(l, "snd_pcm_set_params"));
        write_ = reinterpret_cast<long (*)(void*, const void*, unsigned long)>(dlsym(l, "snd_pcm_writei"));
        recover_ = reinterpret_cast<int (*)(void*, int, int)>(dlsym(l, "snd_pcm_recover"));
        close_ = reinterpret_cast<int (*)(void*)>(dlsym(l, "snd_pcm_close"));
        if (!open || !params || !write_ || !recover_ || !close_ || open(&pcm_, "default", 0, 0) < 0) { pcm_ = nullptr; return; }
        if (params(pcm_, 14 /* float, little endian */, 3 /* interleaved */, 2, 48000, 1, 50000) < 0) { close_(pcm_); pcm_ = nullptr; return; }
        s_.rate(48000);
        t_ = std::thread([this] {
            float b[2 * 480];
            while (!quit_) { s_.render(b, 480, 2); const long n = write_(pcm_, b, 480); if (n < 0 && recover_(pcm_, int(n), 1) < 0) break; }
        });
    }
    ~AlsaSpeaker() override { quit_ = true; if (t_.joinable()) t_.join(); if (pcm_) close_(pcm_); }
    bool works() const { return pcm_ != nullptr; }
private:
    Synth& s_;
    void* pcm_ = nullptr;
    long (*write_)(void*, const void*, unsigned long) = nullptr;
    int (*recover_)(void*, int, int) = nullptr;
    int (*close_)(void*) = nullptr;
    std::atomic<bool> quit_{false};
    std::thread t_;
};
}  // namespace
std::unique_ptr<Speaker> openSpeaker(Synth& s) { auto a = std::make_unique<AlsaSpeaker>(s); if (!a->works()) return nullptr; return a; }
}  // namespace app
