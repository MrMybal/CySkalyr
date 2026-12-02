// CySkalyr - compile-out contract: no SDK include, symbols or argument evaluation.
// Copyright (c) 2026 MrMybal CyberAlien - MIT License
#include "../src/core/Insight.h"

CYSKALYR_TRACE_VALUE_DEFINE(Discarded, "disabled", "items", UnknownSdkType);
int main() {
    int evaluated = 0;
    CYSKALYR_TRACE_SCOPE((++evaluated, "discarded"));
    CYSKALYR_TRACE_VALUE_SET(Discarded, ++evaluated);
    CYSKALYR_TRACE_VALUE_SET(UnknownMetric, UnknownSdk::value());
    return evaluated;
}
