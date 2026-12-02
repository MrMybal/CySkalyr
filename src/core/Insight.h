// CySkalyr - optional instrumentation of compiled implementation boundaries.
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#pragma once

#if defined(CYSKALYR_INSIGHT_ENABLED) && CYSKALYR_INSIGHT_ENABLED
#include <CyInsightLib/Macros.hpp>
static_assert(CYINSIGHTLIB_ENABLED, "The shared CyInsightLib package must enable its instrumentation macros");
#define CYSKALYR_INSIGHT_SCOPE(name) CYI_SCOPE(name)
#else
#define CYSKALYR_INSIGHT_SCOPE(name) ((void)0)
#endif
