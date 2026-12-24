.PHONY: install lint types test coverage check example fixture build clean

install:
	python -m pip install -e ".[dev]"

lint:
	ruff check .
	ruff format --check .

types:
	mypy

test:
	pytest

coverage:
	pytest --cov --cov-report=term-missing --cov-fail-under=90

check: lint types coverage

example:
	orthologfinder analyze --input data/example_sequences \
	  --metadata data/example_metadata/species_metadata.csv --output results/example
	cp results/example/figures/*.png docs/images/

fixture: example
	python -c "import json; d = json.load(open('results/example/results.json')); \
	json.dump(d, open('tests/fixtures/results.json', 'w'), separators=(',', ':'), ensure_ascii=False)"

build:
	python -m build

clean:
	rm -rf build dist *.egg-info .coverage htmlcov .pytest_cache .mypy_cache .ruff_cache
