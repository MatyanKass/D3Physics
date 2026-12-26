// AAudio where there is one (Android 8 and newer), OpenSL ES before.
#include <SLES/OpenSLES.h>
#include <SLES/OpenSLES_Android.h>
#include <dlfcn.h>

#include <mutex>
#include <string>

#include "sound.h"

namespace app {
void logLine(const std::string& s);
namespace {

// The few functions of libaaudio.so that are needed, by the names and numbers of its documentation.
struct AAudio {
    using Data = int32_t (*)(void* stream, void* user, void* samples, int32_t frames);
    using Error = void (*)(void* stream, void* user, int32_t error);
    int32_t (*createBuilder)(void**) = nullptr;
    int32_t (*deleteBuilder)(void*) = nullptr;
    void (*setFormat)(void*, int32_t) = nullptr;
    void (*setChannels)(void*, int32_t) = nullptr;
    void (*setMode)(void*, int32_t) = nullptr;
    void (*setData)(void*, Data, void*) = nullptr;
    void (*setError)(void*, Error, void*) = nullptr;
    int32_t (*open)(void*, void**) = nullptr;
    int32_t (*getRate)(void*) = nullptr;
    int32_t (*getBurst)(void*) = nullptr;
    int32_t (*setBuffer)(void*, int32_t) = nullptr;
    int32_t (*start)(void*) = nullptr;
    int32_t (*stop)(void*) = nullptr;
    int32_t (*close)(void*) = nullptr;
    bool ok = false;
    AAudio() {
        void* l = dlopen("libaaudio.so", RTLD_NOW);
        if (!l) return;
        ok = true;
        auto get = [&](auto& f, const char* name) { f = reinterpret_cast<std::remove_reference_t<decltype(f)>>(dlsym(l, name)); ok = ok && f; };
        get(createBuilder, "AAudio_createStreamBuilder"); get(deleteBuilder, "AAudioStreamBuilder_delete"); get(setFormat, "AAudioStreamBuilder_setFormat");
        get(setChannels, "AAudioStreamBuilder_setChannelCount"); get(setMode, "AAudioStreamBuilder_setPerformanceMode"); get(setData, "AAudioStreamBuilder_setDataCallback");
        get(setError, "AAudioStreamBuilder_setErrorCallback"); get(open, "AAudioStreamBuilder_openStream"); get(getRate, "AAudioStream_getSampleRate"); get(getBurst, "AAudioStream_getFramesPerBurst");
        get(setBuffer, "AAudioStream_setBufferSizeInFrames"); get(start, "AAudioStream_requestStart"); get(stop, "AAudioStream_requestStop"); get(close, "AAudioStream_close");
    }
};

class AAudioSpeaker final : public Speaker {
public:
    AAudioSpeaker(const AAudio& a, Synth& s) : a_(a), s_(s) { open(); }
    ~AAudioSpeaker() override { shut(); }
    bool works() const { return stream_ != nullptr; }
    void tick() override { if (lost_.exchange(false)) { shut(); open(); } }
private:
    void open() {
        void* b = nullptr;
        if (a_.createBuilder(&b) != 0) return;
        a_.setFormat(b, 2);          // AAUDIO_FORMAT_PCM_FLOAT
        a_.setChannels(b, 2);
        a_.setMode(b, 12);           // AAUDIO_PERFORMANCE_MODE_LOW_LATENCY
        a_.setData(b, [](void*, void* user, void* samples, int32_t frames) { static_cast<AAudioSpeaker*>(user)->s_.render(static_cast<float*>(samples), frames, 2); return 0; }, this);
        a_.setError(b, [](void*, void* user, int32_t) { static_cast<AAudioSpeaker*>(user)->lost_ = true; }, this);
        const int32_t r = a_.open(b, &stream_);
        a_.deleteBuilder(b);
        if (r != 0) { stream_ = nullptr; return; }
        s_.rate(float(a_.getRate(stream_)));
        a_.setBuffer(stream_, 3 * a_.getBurst(stream_));
        if (a_.start(stream_) != 0) shut();
    }
    void shut() { if (stream_) { a_.stop(stream_); a_.close(stream_); } stream_ = nullptr; }
    const AAudio& a_;
    Synth& s_;
    void* stream_ = nullptr;
    std::atomic<bool> lost_{false};
};

class SlesSpeaker final : public Speaker {
public:
    explicit SlesSpeaker(Synth& s) : s_(s) {
        s.rate(48000);
        SLEngineItf engine; SLPlayItf play;
        if (slCreateEngine(&engineObj_, 0, nullptr, 0, nullptr, nullptr) != SL_RESULT_SUCCESS || (*engineObj_)->Realize(engineObj_, SL_BOOLEAN_FALSE) != SL_RESULT_SUCCESS) return;
        (*engineObj_)->GetInterface(engineObj_, SL_IID_ENGINE, &engine);
        if ((*engine)->CreateOutputMix(engine, &mix_, 0, nullptr, nullptr) != SL_RESULT_SUCCESS || (*mix_)->Realize(mix_, SL_BOOLEAN_FALSE) != SL_RESULT_SUCCESS) return;
        SLDataLocator_AndroidSimpleBufferQueue from = {SL_DATALOCATOR_ANDROIDSIMPLEBUFFERQUEUE, 2};
        SLDataFormat_PCM pcm = {SL_DATAFORMAT_PCM, 2, SL_SAMPLINGRATE_48, SL_PCMSAMPLEFORMAT_FIXED_16, SL_PCMSAMPLEFORMAT_FIXED_16, SL_SPEAKER_FRONT_LEFT | SL_SPEAKER_FRONT_RIGHT, SL_BYTEORDER_LITTLEENDIAN};
        SLDataSource source = {&from, &pcm};
        SLDataLocator_OutputMix to = {SL_DATALOCATOR_OUTPUTMIX, mix_};
        SLDataSink sink = {&to, nullptr};
        const SLInterfaceID ids[] = {SL_IID_ANDROIDSIMPLEBUFFERQUEUE}; const SLboolean need[] = {SL_BOOLEAN_TRUE};
        if ((*engine)->CreateAudioPlayer(engine, &player_, &source, &sink, 1, ids, need) != SL_RESULT_SUCCESS || (*player_)->Realize(player_, SL_BOOLEAN_FALSE) != SL_RESULT_SUCCESS) return;
        (*player_)->GetInterface(player_, SL_IID_PLAY, &play);
        (*player_)->GetInterface(player_, SL_IID_ANDROIDSIMPLEBUFFERQUEUE, &queue_);
        (*queue_)->RegisterCallback(queue_, [](SLAndroidSimpleBufferQueueItf, void* user) { static_cast<SlesSpeaker*>(user)->more(); }, this);
        more(); more();
        works_ = (*play)->SetPlayState(play, SL_PLAYSTATE_PLAYING) == SL_RESULT_SUCCESS;
    }
    ~SlesSpeaker() override { for (SLObjectItf o : {player_, mix_, engineObj_}) if (o) (*o)->Destroy(o); }
    bool works() const { return works_; }
private:
    void more() {
        float f[2 * kFrames];
        s_.render(f, kFrames, 2);
        int16_t* b = buf_[at_ ^= 1];
        for (int i = 0; i < 2 * kFrames; ++i) b[i] = int16_t(f[i] * 32767);
        (*queue_)->Enqueue(queue_, b, sizeof buf_[0]);
    }
    static constexpr int kFrames = 960;   // 20 ms
    Synth& s_;
    SLObjectItf engineObj_ = nullptr, mix_ = nullptr, player_ = nullptr;
    SLAndroidSimpleBufferQueueItf queue_ = nullptr;
    int16_t buf_[2][2 * kFrames] = {};
    int at_ = 0;
    bool works_ = false;
};

}  // namespace

std::unique_ptr<Speaker> openSpeaker(Synth& s) {
    static const AAudio api;
    if (api.ok) { auto a = std::make_unique<AAudioSpeaker>(api, s); if (a->works()) { logLine("sound: AAudio"); return a; } }
    auto b = std::make_unique<SlesSpeaker>(s);
    if (b->works()) { logLine("sound: OpenSL ES"); return b; }
    logLine("sound: none");
    return nullptr;
}

}  // namespace app
