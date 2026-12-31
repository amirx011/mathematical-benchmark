# SPDX-License-Identifier: GPL-3.0-or-later
# Thin CMake wrapper around the engine-neutral CMake build.

CMAKE ?= cmake
JOBS ?= 2
BUILD_DIR ?= build
CMAKE_FLAGS ?=
CMAKE_CONFIGURE_FLAGS := -S . -B $(BUILD_DIR) $(CMAKE_FLAGS)

.PHONY: all configure build run test unit-test pipeline-test exit-code-test \
	static-gates gates scale-gate refresh-reports check test-all clean

all: build

configure:
	$(CMAKE) $(CMAKE_CONFIGURE_FLAGS)

build: configure
	$(CMAKE) --build $(BUILD_DIR) -j$(JOBS)

run: build gates
	./$(BUILD_DIR)/mathematical_benchmark --engine sympy \
		--cmd "python3 adapters/sympy/adapter.py" --emit-datasets --report-dir .

test: run

unit-test: build
	./$(BUILD_DIR)/unit_tests

pipeline-test: build
	./$(BUILD_DIR)/pipeline_tests

exit-code-test: build
	bash tests/exit_code_tests.sh $(BUILD_DIR)/mathematical_benchmark

static-gates:
	bash scripts/verify_gates.sh --static-only

gates: build
	bash scripts/verify_gates.sh --skip-static $(BUILD_DIR)/mathematical_benchmark

scale-gate: build
	python3 scripts/check_scale_budgets.py --binary $(BUILD_DIR)/mathematical_benchmark

refresh-reports: build
	bash scripts/refresh_reports.sh

check: test-all

test-all: static-gates build
	ctest --test-dir $(BUILD_DIR) --output-on-failure
	bash scripts/verify_gates.sh --skip-static $(BUILD_DIR)/mathematical_benchmark

clean:
	rm -rf $(BUILD_DIR)
