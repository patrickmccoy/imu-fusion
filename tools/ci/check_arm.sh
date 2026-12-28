#!/usr/bin/env bash
# Compiles the library for the STM32F411 (Cortex-M4F, hard float) with the firmware's flags and
# warnings as errors, and prints the code size. Needs arm-none-eabi-g++ on PATH (or set CXX_ARM).
set -euo pipefail
cd "$(dirname "$0")/../.."
CXX_ARM=${CXX_ARM:-arm-none-eabi-g++}
OUT=build-arm
mkdir -p "$OUT"
FLAGS=(-std=c++20 -mcpu=cortex-m4 -mthumb -mfpu=fpv4-sp-d16 -mfloat-abi=hard -Os
       -ffunction-sections -fdata-sections
       -fno-exceptions -fno-rtti -fno-threadsafe-statics
       -Wall -Wextra -Wshadow -Wconversion -Wdouble-promotion -Werror -Iinclude)
"$CXX_ARM" --version | head -1
objs=()
for src in src/*.cpp; do
    obj="$OUT/$(basename "${src%.cpp}").o"
    "$CXX_ARM" "${FLAGS[@]}" -c "$src" -o "$obj"
    objs+=("$obj")
done
"${CXX_ARM%g++}size" "${objs[@]}"
