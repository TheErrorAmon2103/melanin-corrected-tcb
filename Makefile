# Virtual TcB meter: RV32IM firmware + emulator + population sweeps.
.PHONY: all firmware emu test run sweep sweep-device sweep-all mc-library lut clean

all: firmware emu

firmware:
	cd firmware && cargo build --release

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
TRUTH ?= diffusion
OUT = results/$(TRUTH)

sweep: all
	./target/release/tcb-sweep calibrate --truth $(TRUTH) --n 300 --out $(OUT)/factory.cal
	./target/release/tcb-sweep evaluate --truth $(TRUTH) --n 200 --cal $(OUT)/factory.cal --csv $(OUT)/sweep.csv

# Same, with the tissue/serum bilirubin ratio fixed: device error only.
sweep-device: all
	./target/release/tcb-sweep calibrate --truth $(TRUTH) --n 300 --k 0.12 --out $(OUT)-device-only/factory.cal
	./target/release/tcb-sweep evaluate --truth $(TRUTH) --n 200 --k 0.12 --cal $(OUT)-device-only/factory.cal --csv $(OUT)-device-only/sweep.csv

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
