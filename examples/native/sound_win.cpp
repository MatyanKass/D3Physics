// waveOut: old, in every Windows, good enough for this.
#define WIN32_LEAN_AND_MEAN
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#include <mmsystem.h>

#include <atomic>
#include <thread>

#include "sound.h"

namespace app {
namespace {
class WaveSpeaker final : public Speaker {
public:
    explicit WaveSpeaker(Synth& s) : s_(s) {
        WAVEFORMATEX f{};
        f.wFormatTag = WAVE_FORMAT_PCM; f.nChannels = 2; f.nSamplesPerSec = 48000; f.wBitsPerSample = 16; f.nBlockAlign = 4; f.nAvgBytesPerSec = 192000;
        event_ = CreateEventW(nullptr, FALSE, FALSE, nullptr);
        if (waveOutOpen(&out_, WAVE_MAPPER, &f, reinterpret_cast<DWORD_PTR>(event_), 0, CALLBACK_EVENT) != MMSYSERR_NOERROR) { out_ = nullptr; return; }
        s_.rate(48000);
        for (int i = 0; i < kParts; ++i) { head_[i] = {}; head_[i].lpData = reinterpret_cast<LPSTR>(buf_[i]); head_[i].dwBufferLength = sizeof buf_[i]; waveOutPrepareHeader(out_, &head_[i], sizeof head_[i]); head_[i].dwFlags |= WHDR_DONE; }
        t_ = std::thread([this] {
            float v[2 * kFrames];
            while (!quit_) {
                for (int i = 0; i < kParts; ++i) if (head_[i].dwFlags & WHDR_DONE) {
                    s_.render(v, kFrames, 2);
                    for (int k = 0; k < 2 * kFrames; ++k) buf_[i][k] = short(v[k] * 32767);
                    head_[i].dwFlags &= ~DWORD(WHDR_DONE);
                    waveOutWrite(out_, &head_[i], sizeof head_[i]);
                }
                WaitForSingleObject(event_, 50);
            }
        });
    }
    ~WaveSpeaker() override {
        quit_ = true; if (t_.joinable()) t_.join();
        if (out_) { waveOutReset(out_); for (WAVEHDR& h : head_) waveOutUnprepareHeader(out_, &h, sizeof h); waveOutClose(out_); }
        CloseHandle(event_);
    }
    bool works() const { return out_ != nullptr; }
private:
    static constexpr int kParts = 4, kFrames = 480;
    Synth& s_;
    HWAVEOUT out_ = nullptr;
    HANDLE event_ = nullptr;
    WAVEHDR head_[kParts];
    short buf_[kParts][2 * kFrames];
    std::atomic<bool> quit_{false};
    std::thread t_;
};
}  // namespace
std::unique_ptr<Speaker> openSpeaker(Synth& s) { auto a = std::make_unique<WaveSpeaker>(s); if (!a->works()) return nullptr; return a; }
}  // namespace app
