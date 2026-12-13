# Virtual TcB meter: RV32IM firmware + emulator + population sweeps.
.PHONY: all firmware emu test run sweep sweep-device sweep-all mc-library clean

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
# TRUTH=diffusion (fast) or TRUTH=mc (Monte Carlo skin; builds a cached library on first use).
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
	$(MAKE) sweep sweep-device TRUTH=diffusion
	$(MAKE) sweep sweep-device TRUTH=mc

# Build the Monte Carlo skin library (about 5 minutes on 4 cores, cached in target/).
mc-library:
	cargo run --release -p tcb-emu --example mc_build_library

clean:
	cargo clean
	cd firmware && cargo clean
