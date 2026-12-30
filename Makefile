# SPDX-License-Identifier: GPL-3.0-or-later
# Thin CMake wrapper around the engine-neutral CMake build.

CMAKE ?= cmake
JOBS ?= 2
BUILD_DIR ?= build
CMAKE_FLAGS ?=
CMAKE_CONFIGURE_FLAGS := -S . -B $(BUILD_DIR) $(CMAKE_FLAGS)

.PHONY: all configure build run test unit-test pipeline-test exit-code-test \
	test-all clean

all: build

configure:
	$(CMAKE) $(CMAKE_CONFIGURE_FLAGS)

build: configure
	$(CMAKE) --build $(BUILD_DIR) -j$(JOBS)

run: build
	./$(BUILD_DIR)/mathematical_benchmark --engine sympy \
		--cmd "python3 adapters/sympy/adapter.py" --emit-datasets --report-dir .

test: run

unit-test: build
	./$(BUILD_DIR)/unit_tests

pipeline-test: build
	./$(BUILD_DIR)/pipeline_tests

exit-code-test: build
	bash tests/exit_code_tests.sh $(BUILD_DIR)/mathematical_benchmark

test-all: build
	$(CMAKE) --build $(BUILD_DIR) --target test

clean:
	rm -rf $(BUILD_DIR)
