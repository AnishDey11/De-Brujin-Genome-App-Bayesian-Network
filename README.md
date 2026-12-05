# Genome Reconstruction Studio

A FastAPI web application that builds a De Bruijn graph from short DNA reads, enumerates complete Eulerian paths, and ranks candidate genome sequences using Bayesian inference with an explicit sequencing-error model.

## Run on Windows

1. Install Python 3.10 or newer.
2. Extract the project folder.
3. Double-click `run.bat`.
4. Open `http://127.0.0.1:8000` if the browser does not open automatically.

Or run manually:

```bash
python -m venv .venv
.venv\Scripts\activate
pip install -r requirements.txt
python -m uvicorn main:app --reload
```

## Model and assumptions

- Every observed k-mer is a directed edge from its (k-1)-prefix to its (k-1)-suffix. Its observed count is the edge multiplicity.
- Candidate assemblies are complete Eulerian trails that consume all observed edge copies. Identical spelled sequences are deduplicated.
- The prior is uniform over the enumerated complete candidate sequences.
- For a read `r` and candidate genome `G`, the read likelihood is the average over all possible start positions. Each matching base contributes `1-epsilon`; each mismatch contributes `epsilon/3` (uniform substitution-error assumption).
- Reads are treated as conditionally independent given the candidate genome.
- Posterior probabilities are normalized in log space to avoid underflow.

This is a small educational model for synthetic datasets, not a production-grade assembler. It does not model indels, paired-end constraints, coverage bias, or a full sequencing platform error profile. Enumeration is capped to keep the lab-sized interface responsive.

## API

- `GET /api/sample` — sample reads and settings.
- `POST /api/analyze` — analyze reads. JSON body:

```json
{
  "reads": ["ATGCG", "TGCGT", "GCGTA"],
  "k": 3,
  "error_probability": 0.01,
  "max_candidates": 200
}
```

- `GET /docs` — interactive Swagger API documentation.
