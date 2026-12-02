// CySkalyr - application-owned profiling session and live batch statistics.
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include <cyskalyr/CySkalyr.h>
#include <array>
#include <cstdio>
#if CYSKALYR_TRACE_ENABLED
#include <CyInsightLib/CyInsight.hpp>
#endif

int main(int argc, char** argv) {
    using namespace cyskalyr;
#if CYSKALYR_TRACE_ENABLED
    cyi::Session session;
    cyi::Config config;
    config.file = argc > 1 ? argv[1] : "cyskalyr-example.cytrace";
    config.background_thread = false;
    std::string error;
    const bool tracing = session.Start(config, error);
    if (!tracing) std::fprintf(stderr, "Tracing unavailable: %s\n", error.c_str());
    CYI_THREAD_NAME("Application");
#else
    (void)argc;
    (void)argv;
#endif
    std::array<Vec3, 257> points{}, output{};
    for (usize i = 0; i < points.size(); ++i) points[i] = Vec3{static_cast<f32>(i), 0.0f, 0.0f};
    bool ok = true;
    for (u64 frame = 0; frame < 4; ++frame) {
#if CYSKALYR_TRACE_ENABLED
        CYI_FRAME_BEGIN(frame);
#endif
        {
#if CYSKALYR_TRACE_ENABLED
            CYI_SCOPE("Application/Update");
#endif
            const Vec3 offset{10.0f, static_cast<f32>(frame), 0.0f};
            const Mat3x4 matrix = Transform{offset, Quat::identity(), Vec3::one()}.toMat3x4();
            transformPoints(matrix, points.data(), output.data(), points.size());
            for (usize i = 0; i < points.size(); ++i) ok = ok && output[i] == points[i] + offset;
        }
#if CYSKALYR_TRACE_ENABLED
        CYI_FRAME_END();
        if (tracing) {
            session.Pump();
            const auto snapshot = session.Read(); // Outside measured work; this may allocate.
            std::printf("frame %llu: %zu scopes, %llu dropped\n", static_cast<unsigned long long>(frame),
                        snapshot.latest_scopes.size(), static_cast<unsigned long long>(snapshot.dropped));
        }
#endif
    }
#if CYSKALYR_TRACE_ENABLED
    session.Stop(); // Every scope is closed before stopping the application's session.
    if (tracing) std::printf("Capture: %s\n", config.file.empty() ? "live only" : config.file.c_str());
#else
    std::puts("Tracing disabled; build with --trace to capture the batch operations.");
#endif
    return ok ? 0 : 1;
}
