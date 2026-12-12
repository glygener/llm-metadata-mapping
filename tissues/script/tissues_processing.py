import json
import os
import time
from pathlib import Path

import pandas as pd
from dotenv import load_dotenv
from openai import OpenAI
from ols_client import Client
from difflib import SequenceMatcher
import requests
from time import sleep

# File locations

BASE_DIR = Path(__file__).resolve().parents[2]

XLSX_IN = [
    BASE_DIR / "tissues/data/mapping_BS_TissueNoSpecies-mapped.xlsx",
    BASE_DIR / "tissues/data/mapping_BS_TissueWithSpecies-mapped.xlsx",
]

XLSX_OUT = BASE_DIR / "tissues/data/mapping_BS_Tissue-mapped_processed_experiment.xlsx"

# Input columns

INPUT_NAME_COL = "name"
NAMESPACENAME_COL = "namespacename"
NAMESPACEID_COL = "namespaceid"

# OLS client

client = Client("https://www.ebi.ac.uk/ols4/api")

# LLM prompt

PROMPT_FILE = BASE_DIR / "tissues/llm prompts/tissues_llm_prompt.txt"
prompt_template = PROMPT_FILE.read_text(encoding="utf-8")

# OpenAI client

load_dotenv(BASE_DIR / ".env")

api_key = os.getenv("OPENAI_API_KEY")

if not api_key:
    raise ValueError("OPENAI_API_KEY was not found in .env")

llm_client = OpenAI(api_key=api_key)

def translate_tissues(tissue_names):
    prompt = prompt_template.replace(
        "<<TISSUES>>",
        json.dumps(tissue_names, indent=2)
    )

    response = llm_client.chat.completions.create(
        model="gpt-4o",
        messages=[
            {
                "role": "user",
                "content": prompt
            }
        ]
    )

    raw_output = response.choices[0].message.content.strip()

    if raw_output.startswith("```"):
        raw_output = raw_output.strip()
        raw_output = raw_output.removeprefix("```json")
        raw_output = raw_output.removeprefix("```")
        raw_output = raw_output.removesuffix("```")
        raw_output = raw_output.strip()

    records = json.loads(raw_output)

    if not isinstance(records, list):
        raise ValueError("Expected the LLM response to be a JSON array.")

    if len(records) != len(tissue_names):
        raise ValueError(
            f"Expected {len(tissue_names)} results, got {len(records)}"
        )

    required_keys = {"input", "scientific_name"}

    results = {}

    for i, record in enumerate(records):

        if not isinstance(record, dict):
            raise ValueError(
                f"Result {i} is not a JSON object."
            )

        if set(record.keys()) != required_keys:
            raise ValueError(
                "Each LLM result must contain exactly "
                "'input' and 'scientific_name'."
            )

        expected_input = tissue_names[i]
        returned_input = str(record["input"]).strip()

        if expected_input != returned_input:
            raise ValueError(
                f"Input mismatch. Expected '{expected_input}', "
                f"got '{returned_input}'."
            )

        results[returned_input] = record["scientific_name"]

    return results

df = pd.concat(
    [pd.read_excel(file, sheet_name="Mappings") for file in XLSX_IN],
    ignore_index=True
)

df = df.drop_duplicates(subset=["name"]).reset_index(drop=True)

print(f"Loaded {len(df)} unique tissue terms.")
print("Loaded spreadsheet.")
print(f"Rows: {len(df)}")
print(f"Columns: {list(df.columns)}")
print()



OLS_SEARCH_URL = "https://www.ebi.ac.uk/ols4/api/search"
MAX_RETRIES = 3


def normalize_text(text):
    return " ".join(str(text).strip().casefold().split())


def get_synonyms(document):
    synonym_fields = [
        "exact_synonyms",
        "related_synonyms",
        "narrow_synonyms",
        "broad_synonyms"
    ]

    synonyms = []

    for field in synonym_fields:
        values = document.get(field) or []
        if isinstance(values, str):
            values = [values]
        synonyms.extend(values)

    return synonyms


def get_synonym_match_type(document, normalized_term):
    categories = [
        ("exact_synonyms", "Exact synonym", 2),
        ("related_synonyms", "Related synonym", 1),
        ("narrow_synonyms", "Narrow synonym", 1),
        ("broad_synonyms", "Broad synonym", 1)
    ]

    for field, match_type, priority in categories:
        values = document.get(field) or []
        if isinstance(values, str):
            values = [values]

        if any(normalize_text(value) == normalized_term for value in values):
            return match_type, priority

    return "Review candidate", 1


def request_ols_documents(term, exact=False):
    params = {
        "q": term,
        "ontology": "uberon",
        "type": "class",
        "queryFields": "label,synonym",
        "rows": 100
    }

    if exact:
        params["exact"] = "true"

    last_error = None

    for attempt in range(MAX_RETRIES):
        try:
            response = requests.get(
                OLS_SEARCH_URL,
                params=params,
                timeout=30
            )
            response.raise_for_status()

            documents = (
                response.json()
                .get("response", {})
                .get("docs", [])
            )

            return [
                doc for doc in documents
                if str(doc.get("obo_id", "")).startswith("UBERON:")
            ]

        except requests.RequestException as error:
            last_error = error

            if attempt < MAX_RETRIES - 1:
                sleep(2)

    raise last_error


def similarity_score(term, document):
    candidates = [
        document.get("label", ""),
        *get_synonyms(document)
    ]

    return max(
        (
            SequenceMatcher(
                None,
                normalize_text(term),
                normalize_text(candidate)
            ).ratio()
            for candidate in candidates
            if candidate
        ),
        default=0
    )


def select_best_documents(terms, max_candidates=5):
    """
    Search OLS4 using multiple term variants.
    Return exact matches separately from unverified candidates.
    """
    candidates = {}
    search_errors = []

    for term in terms:
        if not term or pd.isna(term):
            continue

        term = str(term).strip()
        if not term:
            continue

        for exact in (True, False):
            try:
                documents = request_ols_documents(term, exact=exact)

                for doc in documents:
                    ontology_id = doc.get("obo_id")
                    if not ontology_id:
                        continue

                    score = similarity_score(term, doc)
                    label = doc.get("label", "")

                    normalized_term = normalize_text(term)
                    normalized_label = normalize_text(label)

                    synonyms = [
                        normalize_text(s)
                        for s in get_synonyms(doc)
                    ]

                    if normalized_label == normalized_term:
                        match_type = "Exact label"
                        priority = 3
                    else:
                        match_type, priority = get_synonym_match_type(
                            doc, normalized_term
                        )

                    existing = candidates.get(ontology_id)

                    candidate = {
                        "label": label,
                        "ontology_id": ontology_id,
                        "matched_query": term,
                        "match_type": match_type,
                        "score": round(score, 3),
                        "priority": priority
                    }

                    if (
                        existing is None
                        or priority > existing["priority"]
                        or (
                            priority == existing["priority"]
                            and score > existing["score"]
                        )
                    ):
                        candidates[ontology_id] = candidate

            except requests.RequestException as error:
                search_errors.append(f"{term}: {error}")

    ranked = sorted(
        candidates.values(),
        key=lambda item: (
            -item["priority"],
            -item["score"],
            item["label"]
        )
    )

    exact_matches = [
        item for item in ranked
        if item["priority"] >= 2
    ]

    review_candidates = [
        item for item in ranked
        if item["priority"] == 1
    ]

    return {
        "exact_matches": exact_matches,
        "review_candidates": review_candidates[:max_candidates],
        "search_errors": search_errors
    }


def lookup_tissue(original_name, scientific_name, reference_name=None):
    """
    Search both original and standardized terms.
    Prefer higher-confidence matches and preserve original-term matches
    when classification priority and score are tied.
    """
    original_term = str(original_name).strip()
    scientific_term = str(scientific_name).strip()

    original_results = select_best_documents([original_term])

    all_candidates = (
        original_results["exact_matches"]
        + original_results["review_candidates"]
    )
    search_errors = list(original_results["search_errors"])

    if (
        scientific_term
        and scientific_term.casefold() != original_term.casefold()
    ):
        standardized_results = select_best_documents([scientific_term])

        all_candidates.extend(
            standardized_results["exact_matches"]
            + standardized_results["review_candidates"]
        )
        search_errors.extend(standardized_results["search_errors"])

    unique_candidates = {}

    for candidate in all_candidates:
        ontology_id = candidate["ontology_id"]
        existing = unique_candidates.get(ontology_id)

        if (
            existing is None
            or candidate["priority"] > existing["priority"]
            or (
                candidate["priority"] == existing["priority"]
                and candidate["score"] > existing["score"]
            )
        ):
            unique_candidates[ontology_id] = candidate

    ranked = sorted(
        unique_candidates.values(),
        key=lambda item: (
            -item["priority"],
            -item["score"],
            item["label"]
        )
    )

    # Prefer exact matches from the original input term.
    # Do not let a standardized-term match override an ambiguous
    # original-term result.
    original_exact_matches = original_results["exact_matches"]

    if original_exact_matches:
        selected = original_exact_matches[0]
        return {
            "ols_name": selected["label"],
            "ontology_id": selected["ontology_id"],
            "match_type": selected["match_type"],
            "matched_query": selected["matched_query"],
            "candidate_list": ranked_candidates_to_json(ranked),
            "search_errors": search_errors
        }

    # If the original term produced only lower-confidence candidates,
    # preserve them for human review instead of selecting a standardized
    # term automatically.
    if original_results["review_candidates"]:
        return {
            "ols_name": None,
            "ontology_id": None,
            "match_type": "Needs manual review",
            "matched_query": None,
            "candidate_list": ranked_candidates_to_json(ranked[:5]),
            "search_errors": search_errors
        }

    # Use standardized-term exact matches only when the original
    # term returned no candidates.
    standardized_exact_matches = [
        item for item in ranked
        if item["priority"] >= 2
        and item["matched_query"].strip().casefold()
        == scientific_term.casefold()
    ]

    if standardized_exact_matches:
        selected = standardized_exact_matches[0]
        return {
            "ols_name": selected["label"],
            "ontology_id": selected["ontology_id"],
            "match_type": selected["match_type"],
            "matched_query": selected["matched_query"],
            "candidate_list": ranked_candidates_to_json(ranked),
            "search_errors": search_errors
        }

    if ranked:
        return {
            "ols_name": None,
            "ontology_id": None,
            "match_type": "Needs manual review",
            "matched_query": None,
            "candidate_list": ranked_candidates_to_json(ranked[:5]),
            "search_errors": search_errors
        }

    return {
        "ols_name": None,
        "ontology_id": None,
        "match_type": "API error" if search_errors else "No candidate found",
        "matched_query": None,
        "candidate_list": "[]",
        "search_errors": search_errors
    }

def ranked_candidates_to_json(candidates):
    return json.dumps([
        {
            "label": item["label"],
            "ontology_id": item["ontology_id"],
            "matched_query": item["matched_query"],
            "match_type": item["match_type"],
            "score": item["score"]
        }
        for item in candidates
    ], ensure_ascii=False)


lookup_cache = {}

unique_tissues = (
    df[INPUT_NAME_COL]
    .dropna()
    .astype(str)
    .str.strip()
    .unique()
)

print(f"Unique tissue terms: {len(unique_tissues)}")
print()

BATCH_SIZE = 10

for start in range(0, len(unique_tissues), BATCH_SIZE):

    batch_names = unique_tissues[start:start + BATCH_SIZE]

    print(
        f"Processing LLM batch {start + 1}-"
        f"{start + len(batch_names)} of {len(unique_tissues)}",
        flush=True
    )

    llm_results = translate_tissues(
        batch_names.tolist()
        if hasattr(batch_names, "tolist")
        else list(batch_names)
    )

    for tissue_name in batch_names:

        scientific_name = llm_results[tissue_name]

        print(f"Processing: {tissue_name}", flush=True)
        print(f"LLM scientific name: {scientific_name}", flush=True)

        reference_name = df.loc[
            df[INPUT_NAME_COL].astype(str).str.strip() == tissue_name,
            NAMESPACENAME_COL
        ].iloc[0]

        result = lookup_tissue(
            tissue_name,
            scientific_name,
            reference_name
        )

        lookup_cache[tissue_name] = {
            "scientific_name": scientific_name,
            **result
        }

        print(
            f"OLS result: {result['ols_name']} | "
            f"{result['ontology_id']} | {result['match_type']}",
            flush=True
        )

        print()

    time.sleep(1)


results = []

for _, row in df.iterrows():

    tissue_name = str(row[INPUT_NAME_COL]).strip()

    result = lookup_cache.get(tissue_name, {})

    scientific_name = result.get("scientific_name")
    ols_name = result.get("ols_name")
    ontology_id = result.get("ontology_id")
    match_type = result.get("match_type", "Not processed")

    original_namespace_id = row[NAMESPACEID_COL]

    if (
        pd.isna(original_namespace_id)
        or str(original_namespace_id).strip() == ""
    ):
        match = ""

    elif (
        ontology_id is not None
        and str(original_namespace_id).strip().upper()
        == str(ontology_id).strip().upper()
    ):
        match = "Yes"

    elif ontology_id is not None:
        match = "No"

    else:
        match = "Not retrieved"

    results.append({
        "name": tissue_name,
        "namespacename": row[NAMESPACENAME_COL],
        "namespaceid": row[NAMESPACEID_COL],
        "scientific_name": scientific_name,
        "ols_name": ols_name,
        "ols_ontology_id": ontology_id,
        "namespaceid_match": match,
        "ols_match_type": match_type,
        "matched_query": result.get("matched_query"),
        "candidate_list": result.get("candidate_list", "[]"),
        "search_errors": result.get("search_errors", [])
    })


output_df = pd.DataFrame(results)

print("\\nFinal results:\\n")

print(
    output_df[
        [
            "name",
            "scientific_name",
            "ols_name",
            "ols_ontology_id",
            "namespaceid_match",
            "ols_match_type"
        ]
    ].to_string(index=False)
)

print("\\nMatch type summary:\\n")
print(output_df["ols_match_type"].value_counts(dropna=False))

print("\\nReference ID comparison:\\n")
print(output_df["namespaceid_match"].value_counts(dropna=False))

output_df.to_excel(
    XLSX_OUT,
    index=False
)

print()
print(f"Saved output to: {XLSX_OUT}")
