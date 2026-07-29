.PHONY: demo test validate uv-check driver-check lint dry-run dag run first-milestone clean-demo

DRIVER_ENV ?= isoform-workflow-driver
SNAKEMAKE = mamba run -n $(DRIVER_ENV) snakemake

demo:
	python3 scripts/run_portable_demo.py

test:
	python3 -m unittest discover -s tests -v

validate: demo test
	python3 scripts/validate_repository.py

uv-check:
	uv lock --check

driver-check:
	mamba run -n $(DRIVER_ENV) snakemake --version
	mamba run -n $(DRIVER_ENV) conda --version
	mamba run -n $(DRIVER_ENV) snakedeploy --version
	mamba run -n $(DRIVER_ENV) python --version
	mamba run -n $(DRIVER_ENV) dot -V

lint:
	$(SNAKEMAKE) --snakefile workflow/Snakefile --lint

dry-run:
	$(SNAKEMAKE) --snakefile workflow/Snakefile --cores 1 --dry-run --printshellcmds

dag:
	mkdir -p results
	$(SNAKEMAKE) --snakefile workflow/Snakefile --cores 1 --dag dot > results/workflow_dag.dot
	mamba run -n $(DRIVER_ENV) dot -Tsvg results/workflow_dag.dot -o results/workflow_dag.svg

run:
	$(SNAKEMAKE) --snakefile workflow/Snakefile --cores 4 --software-deployment-method conda --conda-frontend mamba --printshellcmds --rerun-incomplete

first-milestone: uv-check validate driver-check lint dry-run dag

clean-demo:
	python3 scripts/run_portable_demo.py --clean
