# Virtual TcB meter: RV32IM firmware + emulator + population sweeps.
.PHONY: all firmware emu test run sweep sweep-device clean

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
sweep: all
	./target/release/tcb-sweep calibrate --n 300 --out cal/factory.cal
	./target/release/tcb-sweep evaluate --n 200 --cal cal/factory.cal --csv results/sweep.csv

# Same, with the tissue/serum bilirubin ratio fixed: device error only.
sweep-device: all
	./target/release/tcb-sweep calibrate --n 300 --k 0.12 --out results/device-only/factory.cal
	./target/release/tcb-sweep evaluate --n 200 --k 0.12 --cal results/device-only/factory.cal --csv results/device-only/sweep.csv

clean:
	cargo clean
	cd firmware && cargo clean
