PYTHON ?= .venv/bin/python

.PHONY: setup data analyze notebook test app all

setup:
	python3 -m venv .venv
	.venv/bin/pip install -r requirements.txt

data:
	$(PYTHON) -m src.fetch_data
	$(PYTHON) -m src.prepare_data

analyze:
	MPLCONFIGDIR=.matplotlib $(PYTHON) -m src.run_analysis

notebook:
	MPLCONFIGDIR=.matplotlib $(PYTHON) -m src.build_notebook

test:
	$(PYTHON) -m pytest -q

app:
	$(PYTHON) -m streamlit run app.py

all: data analyze notebook test
