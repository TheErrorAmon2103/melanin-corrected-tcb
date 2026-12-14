# Virtual TcB meter: RISC-V firmware + emulator + population sweeps.
.PHONY: check-rvc all firmware emu test run sweep sweep-device sweep-all mc-library lut clean

all: firmware emu

# Two builds of the same firmware: RV32IM (soft-float) and RV32IMAFC (hardware FPU).
firmware:
	cd firmware && cargo build --release
	cd firmware && cargo build --release --target riscv32imafc-unknown-none-elf

emu:
	cargo build --release

test: firmware
	cargo test --release

# One virtual baby (pass options with ARGS="--melanin 0.35 --tsb 18")
run: all
	./target/release/tcb-emu $(ARGS)

# Factory calibration on light skin, then evaluation across all skin tones.
# TRUTH = diffusion  diffusion-theory skin (fast)
#         mc         Monte Carlo skin, the library the firmware's lookup table is built from
#         mc-b       Monte Carlo skin, same structure, independent photons (the fair test of D)
#         mc-alt     Monte Carlo skin with a different structure (dermis, g, fat)
# MC libraries are built and cached on first use (about 5 minutes each on 4 cores).
# CORE  = im   soft-float RV32IM build (default)
#         fpu  RV32IMAFC build; same readings, fewer cycles (results go to results/<truth>-fpu)
TRUTH ?= diffusion
CORE ?= im
OUT = results/$(TRUTH)$(if $(filter fpu,$(CORE)),-fpu,)

sweep: all
	./target/release/tcb-sweep calibrate --truth $(TRUTH) --n 300 --fw $(CORE) --out $(OUT)/factory.cal
	./target/release/tcb-sweep evaluate --truth $(TRUTH) --n 200 --fw $(CORE) --cal $(OUT)/factory.cal --csv $(OUT)/sweep.csv

# Same, with the tissue/serum bilirubin ratio fixed: device error only.
sweep-device: all
	./target/release/tcb-sweep calibrate --truth $(TRUTH) --n 300 --k 0.12 --fw $(CORE) --out $(OUT)-device-only/factory.cal
	./target/release/tcb-sweep evaluate --truth $(TRUTH) --n 200 --k 0.12 --fw $(CORE) --cal $(OUT)-device-only/factory.cal --csv $(OUT)-device-only/sweep.csv

sweep-all:
	$(MAKE) sweep sweep-device TRUTH=mc-b
	$(MAKE) sweep TRUTH=mc-alt
	$(MAKE) sweep sweep-device TRUTH=mc
	$(MAKE) sweep sweep-device TRUTH=diffusion

# Build the three Monte Carlo skin libraries (cached in target/mc-cache).
mc-library:
	cargo run --release -p tcb-emu --example mc_build_library mc
	cargo run --release -p tcb-emu --example mc_build_library mc-b
	cargo run --release -p tcb-emu --example mc_build_library mc-alt

# Rebuild the firmware's MC lookup table from the "mc" library (committed in firmware/lut/).
lut:
	cargo run --release -p tcb-emu --example build_lut

clean:
	cargo clean
	cd firmware && cargo clean

# Cross-check the emulator's compressed-instruction decoder against LLVM's disassembler.
check-rvc: firmware
	cargo build --release -p tcb-emu --example rvc_expand
	python3 tools/check_rvc.py
