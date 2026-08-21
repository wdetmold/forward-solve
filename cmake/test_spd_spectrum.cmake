# Reference problem at d=(1,2,3), L=7.8 fm, m1=1.1 GeV, m2=2.7 GeV.
# The channel coefficients directly parameterize p^(2l+1) cot(delta_l):
# S = (-1.4 fm^-1, 1.4 fm, 0.1 fm^3)
# P = (0 fm^-3, -7.3 fm^-1, 2.5 fm)
# D = (10 fm^-5, 0.5 fm^-3)
# The barrier-removed S-D coupling is (-0.1, 0.7 fm^2).

if(NOT DEFINED SPECTRUM_EXECUTABLE)
    message(FATAL_ERROR "SPECTRUM_EXECUTABLE was not provided")
endif()

execute_process(
    COMMAND "${SPECTRUM_EXECUTABLE}"
        --boost 1 2 3
        --L 7.8
        --m1 1.1
        --m2 2.7
        --channel 1,1,0:-1.4,1.4,0.1
        --channel 1,1,1:0,-7.3,2.5
        --channel 1,1,2:10.0,0.5
        --coupling 0,2:-0.1,0.7
        --nlevels 10
        --dp-only
    RESULT_VARIABLE spectrum_status
    OUTPUT_VARIABLE spectrum_output
    ERROR_VARIABLE spectrum_error)

if(NOT spectrum_status EQUAL 0)
    message(FATAL_ERROR
        "S/P/D reference spectrum failed with status ${spectrum_status}:\n"
        "${spectrum_error}\n${spectrum_output}")
endif()

set(reference_elab_gev
    3.514939457012
    3.846220229180
    3.846262272374
    3.846308852829
    3.851156324627
    3.851323850401
    3.851336102662
    3.853945598201
    3.854115236021
    3.854131365541)

foreach(reference IN LISTS reference_elab_gev)
    string(FIND "${spectrum_output}" "${reference}" position)
    if(position EQUAL -1)
        message(FATAL_ERROR
            "missing reference Elab energy ${reference} GeV:\n"
            "${spectrum_output}")
    endif()
endforeach()

string(FIND "${spectrum_output}"
    "DP consistency: all requested roots passed all three methods"
    consistency_position)
if(consistency_position EQUAL -1)
    message(FATAL_ERROR "three-method DP consensus was not reported")
endif()

message(STATUS "validated ten-level S/P/D reference spectrum")
