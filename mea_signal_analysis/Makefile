PYTHON ?= python
INPUT_DIR ?= data
OUTPUT_DIR ?= outputs/full_run
PREFIX ?= combined
RECORDING_JOBS ?= 10
STTC_JOBS ?= 1

.PHONY: full-detached sttc-detached batch-detached

full-detached:
	$(PYTHON) scripts/launch_detached.py --output-dir "$(OUTPUT_DIR)" --progress-window -- $(PYTHON) scripts/run_full_pipeline.py --input-dir "$(INPUT_DIR)" --output-root "$(OUTPUT_DIR)" --prefix "$(PREFIX)" --skip-existing --recording-jobs $(RECORDING_JOBS) --sttc-n-jobs $(STTC_JOBS)

sttc-detached:
	$(PYTHON) scripts/launch_detached.py --output-dir "$(OUTPUT_DIR)" --progress-window -- $(PYTHON) scripts/compute_connectivity_sttc.py --input-csv "$(INPUT_CSV)" --output-dir "$(OUTPUT_DIR)" --prefix "$(PREFIX)" --skip-existing --lag-ms 50 --n-surrogates 100 --rng-seed 42

batch-detached:
	$(PYTHON) scripts/launch_detached.py --output-dir "$(OUTPUT_DIR)" --progress-window -- $(PYTHON) scripts/batch_process_axion_spikes.py --input-dir "$(INPUT_DIR)" --output-dir "$(OUTPUT_DIR)" --pattern "*_spike_list.csv" --recursive --skip-existing --n-jobs $(RECORDING_JOBS)
