# igvplot developer tasks
.PHONY: install test lint build gallery docs clean release-help

VENV := .venv
PY := $(VENV)/bin/python

install:            ## create venv + editable install
	python -m venv $(VENV)
	$(PY) -m pip install -U pip
	$(PY) -m pip install -e ".[dev]"

test:               ## run the test suite (warnings-as-errors via pyproject filterwarnings)
	$(PY) -m pytest -q

lint:               ## ruff check
	$(VENV)/bin/ruff check igvplot scripts examples tests

build:              ## build wheel + sdist
	$(PY) -m build

gallery:            ## regenerate and verify all README example images
	$(PY) examples/generate_gallery.py --check-readme

docs:               ## regenerate all figures and build the static HTML docs site
	$(PY) scripts/build_docs.py --with-figures

clean:              ## remove build artifacts
	rm -rf build dist *.egg-info .pytest_cache

release-help:       ## show release commands
	@echo "python scripts/bump_version.py --minor --tag && git push && git push --tags"
