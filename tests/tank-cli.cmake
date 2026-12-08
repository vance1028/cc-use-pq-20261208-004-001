cmake_minimum_required(VERSION 3.16)
file(REMOVE_RECURSE "${WORK}")
file(MAKE_DIRECTORY "${WORK}")
set(plan "${SOURCE}/fixtures/tank.plan")

function(tank_cli expected)
    execute_process(COMMAND "${PROGRAM}" "${plan}" ${ARGN}
        RESULT_VARIABLE status OUTPUT_VARIABLE out ERROR_VARIABLE err)
    if(NOT status EQUAL expected)
        message(FATAL_ERROR "unexpected status ${status}\n${out}\n${err}")
    endif()
    set(out "${out}" PARENT_SCOPE)
    set(err "${err}" PARENT_SCOPE)
endfunction()

# --check reports the cylinder and its projected period volumes.
tank_cli(0 --check)
if(NOT out MATCHES "cells=1 periods=3 windows=2 duration_us=2200000")
    message(FATAL_ERROR "tank calendar summary missing: ${out}")
endif()
if(NOT out MATCHES "tank far node=far capacity_L=30 initial_L=5 initial_mg_per_L=8")
    message(FATAL_ERROR "tank declaration missing from check output: ${out}")
endif()
if(NOT out MATCHES "tank_end retain volume_L=7" OR
   NOT out MATCHES "tank_end deliver volume_L=5.5")
    message(FATAL_ERROR "tank trajectory missing from check output: ${out}")
endif()

# Full run publishes all reports, including tanks.csv.
tank_cli(0 "${WORK}/tank-out")
foreach(name receipts.csv inventory.csv terminals.csv junctions.csv tanks.csv field.csv)
    if(NOT EXISTS "${WORK}/tank-out/${name}")
        message(FATAL_ERROR "missing report ${name}")
    endif()
endforeach()
file(READ "${WORK}/tank-out/receipts.csv" receipts)
if(NOT receipts MATCHES "old_batch,near_draw,1200000,2200000,[^\n]+,accepted")
    message(FATAL_ERROR "old-batch receipt not published as expected:\n${receipts}")
endif()
if(NOT receipts MATCHES "quiet,far_draw,0,2200000,0,0,,0,0,no_volume")
    message(FATAL_ERROR "quiet receipt missing")
endif()
file(READ "${WORK}/tank-out/tanks.csv" tanks)
if(NOT tanks MATCHES "^period,tank,junction,capacity_L" OR
   NOT tanks MATCHES "retain,far,far,30," OR
   NOT tanks MATCHES "hold,far,far,30," OR
   NOT tanks MATCHES "deliver,far,far,30,")
    message(FATAL_ERROR "tank inventory rows wrong:\n${tanks}")
endif()
if(NOT tanks MATCHES "retain,far,far,30,0,1000000,[0-9]+,5,")
    message(FATAL_ERROR "retain tank opening inventory wrong:\n${tanks}")
endif()
file(READ "${WORK}/tank-out/junctions.csv" junctions)
if(NOT junctions MATCHES "volume_residual_L,mass_residual_mg")
    message(FATAL_ERROR "junctions report schema lost its residual columns")
endif()

# Cross-check the published bundle against the independent Python RK4 reference.
execute_process(COMMAND python3 -I "${SOURCE}/tools/tank_reference.py" --check "${WORK}/tank-out"
    RESULT_VARIABLE py_status OUTPUT_VARIABLE py_out ERROR_VARIABLE py_err)
if(NOT py_status EQUAL 0)
    message(FATAL_ERROR "independent tank reference mismatch:\n${py_out}\n${py_err}")
endif()

# Repeated runs are deterministic and outputs are not overwritten.
tank_cli(0 "${WORK}/tank-second")
file(SHA256 "${WORK}/tank-out/tanks.csv" left)
file(SHA256 "${WORK}/tank-second/tanks.csv" right)
if(NOT left STREQUAL right)
    message(FATAL_ERROR "tank report not reproducible")
endif()
tank_cli(1 "${WORK}/tank-out")
if(NOT err MATCHES "already exists")
    message(FATAL_ERROR "existing tank output must be rejected")
endif()

# Out-of-range conditions are rejected at plan compile, before any output dir.
file(READ "${plan}" input)
string(REPLACE "tank far 30 5 8" "tank far 6.5 5 8" overflow "${input}")
set(overflow_plan "${WORK}/overflow.plan")
file(WRITE "${overflow_plan}" "${overflow}")
execute_process(COMMAND "${PROGRAM}" "${overflow_plan}" "${WORK}/overflow-out"
    RESULT_VARIABLE status OUTPUT_VARIABLE out ERROR_VARIABLE err)
if(NOT status EQUAL 1 OR NOT err MATCHES "capacity" OR EXISTS "${WORK}/overflow-out")
    message(FATAL_ERROR "overflow must be rejected before publication: status=${status} err=${err}")
endif()
execute_process(COMMAND "${PROGRAM}" "${overflow_plan}" --check
    RESULT_VARIABLE status OUTPUT_VARIABLE out ERROR_VARIABLE err)
if(NOT status EQUAL 1 OR NOT err MATCHES "capacity")
    message(FATAL_ERROR "overflow --check must fail: ${err}")
endif()

string(REPLACE "period deliver 1000000" "period deliver 6000000" drained "${input}")
string(REPLACE "window old_batch near_draw 1200000 2200000"
       "window old_batch near_draw 1200000 7200000" drained "${drained}")
string(REPLACE "window quiet far_draw 0 2200000"
       "window quiet far_draw 0 7200000" drained "${drained}")
set(empty_plan "${WORK}/empty.plan")
file(WRITE "${empty_plan}" "${drained}")
execute_process(COMMAND "${PROGRAM}" "${empty_plan}" "${WORK}/empty-out"
    RESULT_VARIABLE status OUTPUT_VARIABLE out ERROR_VARIABLE err)
if(NOT status EQUAL 1 OR NOT err MATCHES "empty" OR EXISTS "${WORK}/empty-out")
    message(FATAL_ERROR "over-drain must be rejected before publication: status=${status} err=${err}")
endif()
