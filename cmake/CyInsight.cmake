# Optional experiment: the application supplies one compatible shared runtime.
# Normal builds neither look up nor download CyInsightLib.
if(CYSKALYR_INSIGHT)
    if(NOT TARGET CyInsightLib::CyInsightLib)
        find_package(CyInsightLib 0.1.0 CONFIG REQUIRED)
    endif()
    get_target_property(_cyskalyr_insight_type CyInsightLib::CyInsightLib TYPE)
    if(NOT _cyskalyr_insight_type STREQUAL "SHARED_LIBRARY")
        message(FATAL_ERROR "CYSKALYR_INSIGHT requires one shared CyInsightLib runtime supplied by the application or an installed package")
    endif()
    target_link_libraries(cyskalyr PRIVATE CyInsightLib::CyInsightLib)
    target_compile_definitions(cyskalyr PRIVATE CYSKALYR_INSIGHT_ENABLED=1)
    message(STATUS "CySkalyr: CyInsightLib batch instrumentation enabled")
endif()
