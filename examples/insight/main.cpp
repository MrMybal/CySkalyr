// CySkalyr - application-owned CyInsightLib integration and capture.
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include <cyskalyr/CySkalyr.h>
#include <CyInsightLib/Macros.hpp>
#if CYINSIGHTLIB_ENABLED
#include <CyInsightLib/Trace.hpp>
#endif
#include <algorithm>
#include <array>
#include <barrier>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <map>
#include <string>
#include <thread>
#include <utility>
#include <vector>

static_assert(CYSKALYR_TRACE_ENABLED == CYINSIGHTLIB_ENABLED,
              "Use one trace mode for the application and the shared runtime package");

namespace {
using namespace cyskalyr;
constexpr usize kPoints = 257; // Exercises full SIMD blocks and the tail.
constexpr unsigned kFrames = 12;
constexpr unsigned kProducers = 3;
constexpr u64 kSeed = 14695981039346656037ull;
CYI_COUNTER_DEFINE(Batches, "CySkalyrApp/batches", "batches");
CYI_VALUE_DEFINE(Digest, "CySkalyrApp/digest", "bits", UInt64);
CYI_TYPE_DEFINE(Metadata, "org.cyngine.cyskalyr-integration", 1, "application/json", "{}");

u64 mix(u64 hash, u64 value) { return (hash ^ value) * 1099511628211ull; }
struct WorkResult { u64 digest = kSeed; bool ok = true; };
WorkResult work(unsigned salt) {
    std::array<Vec3, kPoints> input{}, transformedPoints{}, relative{};
    std::array<DVec3, kPoints> world{};
    std::array<f32, kPoints> x{}, y{}, z{};
    const DVec3 origin{1.0e12, -2.0e12, 3.0e12};
    const Vec3 offset{64.0f, -32.0f, 16.0f};
    const Mat3x4 matrix = Transform{offset, Quat::identity(), Vec3::one()}.toMat3x4();
    for (usize i = 0; i < kPoints; ++i) {
        input[i] = {static_cast<f32>(i) * 0.25f, static_cast<f32>(i % 7) * 0.5f,
                    -static_cast<f32>(i) * 0.125f};
        world[i] = origin + DVec3(input[i]);
        x[i] = input[i].x; y[i] = input[i].y; z[i] = input[i].z;
    }
    transformPoints(matrix, input.data(), transformedPoints.data(), kPoints);
    worldToCameraRelative(world.data(), origin, relative.data(), kPoints);
    const Aabb box = boundsOfPoints({x.data(), y.data(), z.data()}, kPoints);
    WorkResult result{mix(kSeed, salt), true};
    for (usize i = 0; i < kPoints; ++i) {
        result.ok = result.ok && transformedPoints[i] == input[i] + offset && relative[i] == input[i];
        for (f32 value : {transformedPoints[i].x, transformedPoints[i].y, transformedPoints[i].z,
                          relative[i].x, relative[i].y, relative[i].z}) {
            result.digest = mix(result.digest, std::bit_cast<u32>(value));
        }
    }
    result.ok = result.ok && box.lower == Vec3{0.0f, 0.0f, -32.0f} && box.upper == Vec3{64.0f, 3.0f, 0.0f};
    CYI_COUNTER_ADD(Batches, 1);
    return result;
}

#if CYINSIGHTLIB_ENABLED
bool containsLibraryAndApp(const cyi::Snapshot& snapshot) {
    bool app = false, library = false;
    for (const auto& scope : snapshot.latest_scopes) {
        app = app || scope.name == "CySkalyrApp/Frame";
        library = library || scope.name == "CySkalyr/transformPoints/Mat3x4.AoS";
    }
    return app && library;
}
struct Capture : cyi::TraceVisitor {
    std::map<u64, cyi::SiteInfo> sites;
    std::map<std::string, u64> scopeCounts;
    std::map<std::pair<std::uint32_t, u64>, cyi::TraceEvent> scopes;
    std::vector<std::string> threads;
    u64 batches = 0, logs = 0, metadata = 0, digest = 0, batchSizes = 0;
    bool ok = true;
    void Site(const cyi::SiteInfo& site) override { sites.emplace(site.id, site); }
    void Event(const cyi::TraceEvent& event) override {
        if (event.kind == cyi::Kind::Scope) {
            const auto site = sites.find(event.site);
            ok = ok && site != sites.end() && event.end_ns >= event.timestamp_ns;
            if (site != sites.end()) ++scopeCounts[site->second.name];
            scopes.emplace(std::make_pair(event.thread, event.scope), event);
        } else if (event.kind == cyi::Kind::ThreadName) {
            threads.push_back(event.text);
        } else if (event.kind == cyi::Kind::CounterAdd && sites.at(event.site).name == "CySkalyrApp/batches") {
            ++batches;
            ok = ok && event.value.AsSigned() == 1;
        } else if (event.kind == cyi::Kind::Log && sites.at(event.site).name == "CySkalyrApp") {
            ++logs;
            ok = ok && !event.text.empty();
        } else if (event.kind == cyi::Kind::Value) {
            const auto& name = sites.at(event.site).name;
            if (name == "CySkalyrApp/digest") digest = event.value.AsUnsigned();
            if (name == "CySkalyr/BatchElements") {
                ++batchSizes;
                ok = ok && event.value.AsUnsigned() == kPoints;
            }
        } else if (event.kind == cyi::Kind::Custom) {
            ++metadata;
            const std::string text(event.payload.begin(), event.payload.end());
            ok = ok && text == R"({"scenario":"CySkalyr","points":257})";
        }
    }
    bool verify(u64 expectedDigest) const {
        const u64 expected = kFrames * kProducers;
        for (const auto* name : {"CySkalyr/transformPoints/Mat3x4.AoS", "CySkalyr/worldToCameraRelative/AoS",
                                 "CySkalyr/boundsOfPoints/SoA"}) {
            auto it = scopeCounts.find(name);
            if (it == scopeCounts.end() || it->second != expected) return false;
        }
        if (!ok || batches != expected || batchSizes != 3 * expected || logs != 2 || metadata != 1 || digest != expectedDigest ||
            threads.size() != kProducers) return false;
        for (const auto& [key, event] : scopes) {
            if (event.parent == 0) continue;
            auto parent = scopes.find({key.first, event.parent});
            if (parent == scopes.end() || parent->second.timestamp_ns > event.timestamp_ns ||
                event.end_ns > parent->second.end_ns || event.depth != parent->second.depth + 1) return false;
        }
        return true;
    }
};
#endif
} // namespace

int main(int argc, char** argv) {
    bool inactive = false, background = false, liveOnly = false, expectFailure = false;
    std::string file = "cyskalyr.cytrace";
    for (int i = 1; i < argc; ++i) {
        const std::string arg = argv[i];
        if (arg == "--inactive") inactive = true;
        else if (arg == "--background") background = true;
        else if (arg == "--live-only") liveOnly = true;
        else if (arg == "--expect-start-failure") expectFailure = true;
        else if (arg == "--file" && i + 1 < argc) file = argv[++i];
        else return 2;
    }
    bool traceOk = true;
#if CYINSIGHTLIB_ENABLED
    cyi::Session session; // Only the application creates a session or chooses a file.
    cyi::Config config;
    config.file = liveOnly ? "" : file;
    if (expectFailure) config.file = "missing-cyskalyr-directory/capture.cytrace";
    config.max_threads = kProducers;
    config.events_per_thread = 512;
    config.background_thread = background;
    std::string error;
    const bool started = !inactive && session.Start(config, error);
    traceOk = inactive || (expectFailure ? !started && !error.empty() : started);
    if (!inactive && !started) std::fprintf(stderr, "Trace unavailable: %s\n", error.c_str());
#endif
    (void)inactive; (void)background; (void)liveOnly; (void)expectFailure;
    CYI_THREAD_NAME("CySkalyrApp/Main");
    CYI_LOG(Info, "CySkalyrApp", "Capture started");
    const char metadata[] = R"({"scenario":"CySkalyr","points":257})";
    (void)metadata;
    CYI_EVENT_DATA("CySkalyrApp/metadata", Metadata, cyi::Bytes{metadata, sizeof(metadata) - 1});
    std::array<WorkResult, kProducers> results{};
    std::barrier rendezvous(static_cast<std::ptrdiff_t>(kProducers));
    std::array<std::thread, kProducers - 1> workers;
    for (unsigned id = 1; id < kProducers; ++id) {
        workers[id - 1] = std::thread([&, id] {
            CYI_THREAD_NAME(id == 1 ? "CySkalyrApp/Worker1" : "CySkalyrApp/Worker2");
            for (unsigned frame = 0; frame < kFrames; ++frame) {
                rendezvous.arrive_and_wait();
                {
                    CYI_SCOPE("CySkalyrApp/Worker");
                    const auto value = work(frame * kProducers + id);
                    results[id].digest = mix(results[id].digest, value.digest);
                    results[id].ok = results[id].ok && value.ok;
                }
                rendezvous.arrive_and_wait();
            }
        });
    }
    for (unsigned frame = 0; frame < kFrames; ++frame) {
        CYI_FRAME_BEGIN(frame);
        rendezvous.arrive_and_wait();
        {
            CYI_SCOPE("CySkalyrApp/Frame");
            const auto value = work(frame * kProducers);
            results[0].digest = mix(results[0].digest, value.digest);
            results[0].ok = results[0].ok && value.ok;
        }
        rendezvous.arrive_and_wait();
        CYI_FRAME_END();
#if CYINSIGHTLIB_ENABLED
        if (started && !background) {
            session.Pump(); // Outside measured work; workers are waiting for the next frame.
            const auto snapshot = session.Read();
            traceOk = traceOk && containsLibraryAndApp(snapshot) && snapshot.error.empty();
        }
#endif
    }
    for (auto& worker : workers) worker.join();
    u64 digest = kSeed;
    bool workOk = true;
    for (const auto& result : results) {
        digest = mix(digest, result.digest);
        workOk = workOk && result.ok;
    }
    CYI_VALUE_SET(Digest, digest);
    CYI_LOG(Debug, "CySkalyrApp", "Workload completed");
#if CYINSIGHTLIB_ENABLED
    session.Stop(); // All producers joined and every scope closed first.
    if (started) {
        const auto snapshot = session.Read();
        const auto counter = std::find_if(snapshot.values.begin(), snapshot.values.end(),
                                         [](const auto& value) { return value.name == "CySkalyrApp/batches"; });
        traceOk = traceOk && containsLibraryAndApp(snapshot) && snapshot.error.empty() &&
                  snapshot.dropped == 0 && snapshot.oversized == 0 && snapshot.live_dropped == 0 &&
                  snapshot.pending_metrics == 0 && counter != snapshot.values.end() &&
                  counter->value.AsSigned() == kFrames * kProducers && snapshot.frames.size() == kFrames &&
                  std::all_of(snapshot.frames.begin(), snapshot.frames.end(), [](const auto& frame) { return frame.complete; });
        std::printf("live_events=%llu dropped=%llu frames=%zu scopes=%zu\n",
                    static_cast<unsigned long long>(snapshot.events),
                    static_cast<unsigned long long>(snapshot.dropped), snapshot.frames.size(), snapshot.latest_scopes.size());
        if (!config.file.empty()) {
            Capture capture;
            cyi::TraceSummary summary;
            const bool read = cyi::ReadTrace(config.file, capture, summary, error, false);
            traceOk = traceOk && read && summary.complete && summary.dropped == 0 && summary.oversized == 0 &&
                      summary.warning.empty() && capture.verify(digest);
            std::printf("file_events=%llu trace_ok=%d path=%s\n", static_cast<unsigned long long>(summary.events),
                        traceOk ? 1 : 0, config.file.c_str());
            if (!error.empty()) std::fprintf(stderr, "%s\n", error.c_str());
        }
    }
#endif
    std::printf("trace=%d digest=%016llx work_ok=%d trace_ok=%d\n", CYINSIGHTLIB_ENABLED,
                static_cast<unsigned long long>(digest), workOk ? 1 : 0, traceOk ? 1 : 0);
    return workOk && traceOk ? 0 : 1;
}
