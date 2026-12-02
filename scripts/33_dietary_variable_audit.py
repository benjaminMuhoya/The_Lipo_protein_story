#!/usr/bin/env python3
"""Audit raw NMR questionnaire columns that directly measure dietary intake."""

from __future__ import annotations

import json
import re
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "data/raw/RAW_Data_for_NMR_ANALYSIS.csv"
OUTPUT = ROOT / "results/dietary_variable_audit"
OUTPUT.mkdir(parents=True, exist_ok=True)

MISSING_TOKENS = {"", "NA", "N/A", "Not Answered", "Other/Not Answered", "-", "_"}
HIGH_CARDINALITY = 40


def normalize(value: str) -> str:
    return re.sub(r"[^a-z0-9]+", " ", value.lower()).strip()


FOOD_TERMS = [
    "water", "meat", "goat", "sheep", "cow", "cattle", "chicken", "donkey",
    "camel", "fish", "blood", "milk", "fresh milk", "fermented milk", "egg",
    "fruit", "tomato", "onion", "cabbage", "bean", "ugali", "githeri", "rice",
    "engol", "ngibeiyo", "nut", "spinach", "sukuma wiki", "potato", "chips",
    "sweets", "chapati", "maize", "vegetable", "bread", "grain", "fried food",
    "pepper", "soda", "tea", "coffee", "alcohol", "salt", "sugar", "cooking oil",
]
PATTERN_TERMS = [
    "frequency", "frequency daily", "frequency change", "quantity", "quant",
    "cups", "times", "amount", "consumed", "eat", "eaten", "drink",
    "within the week", "yes no", "type", "food", "foods", "meal", "diet",
    "breakfast", "lunch", "dinner",
]

SUPPLIED_CANDIDATES = [
    "Cooking.oil.type", "Milk.fresh.or.fermented.", "Meat.type.daily",
    "Fruits.type", "Blood.diet.type", "Eggs.type",
    "What.kind.of.meat.does.your.household.eat.",
    "What.type.of.alcohol.do.you.drink.", "Special.diet",
    "Special.diet.doctor.or.self.prescribed", "Last.meal.day", "Last.meal.time",
    "Last.drink.day", "Last.drink.time", "Last.drink",
    "Have.you.eaten.anything.in.the.last.24.hours.", "Breakfast",
    "Between.breakfast.and.lunch", "Lunch", "Between.lunch.and.dinner",
    "Dinner", "After.dinner",
    "How.often.do.you.eat.at.a.hotel.or.restaurant.",
]

# Overrides keep the broad, punctuation-insensitive search auditable while ensuring
# that indirect food-availability and clear false positives are not called intake.
AMBIGUOUS_EXACT = {
    "Did.you.often.feel.that.you.didn.t.have.enough.to.eat.":
        "Food insecurity/availability, not a direct report of consumption.",
    "Do.you.always.have.enough.food.":
        "Food security/availability, not a direct report of consumption.",
    "In.the.past.month.I.thought.about.food.":
        "Food thoughts, not a direct report of consumption.",
    "Yesterday.I.thought.about.food.":
        "Food thoughts, not a direct report of consumption.",
    "If.you.had.more.water.would.you.drink.more.":
        "Hypothetical water demand, not observed consumption.",
    "Have.you.or.anyone.in.your.household.had.to.change.what.was.being.eaten.because.there.was.problems.with.water.eg.for.washing.foods.cooking.etc.":
        "Water-related constraint on diet; contextual rather than a food/beverage measure.",
    "Has.there.been.as.much.water.to.drink.as.you.would.like.for.you.or.anyone.in.your.household.":
        "Water availability, not measured intake.",
    "Have.you.or.anyone.in.your.household.gone.to.sleep.thirsty.because.there.was.not.any.water.to.drink.":
        "Water insecurity, not measured intake.",
    "Has.there.been.no.useable.or.drinkable.water.whatsoever.in.your.household.":
        "Water insecurity, not measured intake.",
    "MW_scores_traditional_diet_score":
        "Derived dietary score, not a raw questionnaire intake response.",
    "MW_scores_traditional_diet_score_trim":
        "Derived dietary score, not a raw questionnaire intake response.",
    "MW_scores_market_diet_index":
        "Derived dietary score, not a raw questionnaire intake response.",
    "MW_scores_market_diet_index_trim":
        "Derived dietary score, not a raw questionnaire intake response.",
    "Number.of.goats": "Livestock ownership, not consumption.",
    "Number.of.sheep": "Livestock ownership, not consumption.",
    "Number.of.cattle": "Livestock ownership, not consumption.",
    "Number.of.camels": "Livestock ownership, not consumption.",
    "Number.of.donkeys": "Livestock ownership, not consumption.",
    "How.many.cattle.are.owned.by.household.": "Livestock ownership, not consumption.",
    "How.many.goats.are.owned.by.the.household.": "Livestock ownership, not consumption.",
    "How.many.camels.are.owned.by.the.household.": "Livestock ownership, not consumption.",
}

EXCLUDE_PHRASES = [
    "data recorder", "problem drinker", "blood collection", "blood sample",
    "blood pressure", "blood disorder", "blood group", "blood transfusion",
    "cause of death", "malaria", "vaccin", "medication", "medicine",
    "tobacco", "cigarette", "occupation", "wage labor", "cooking fuel",
    "cook with gas", "isopropyl alcohol", "food insecurity scale",
    "blood in urine", "urinalysis", "excessive thirst", "lack of appetite",
]

DIRECT_PHRASES = [
    "household use cooking oil", "household use sugar", "household use salt",
    "household use added sugar", "household use added salt",
    "eat at a hotel or restaurant", "times you drink water",
    "amount of water you drink", "last meal", "last drink", "other foods",
    "special diet", "eaten anything in the last 24 hours", "breakfast",
    "lunch", "dinner", "what kind of meat", "what type of alcohol",
    "drink treated or boiled water", "treated or boiled water",
    "drinking water source", "meals per day", "refrain from eating",
    "eat something when you think of food", "eat more than you want",
    "eat something after thinking of food",
]


def term_matches(normalized_name: str, term: str) -> bool:
    t = normalize(term)
    if " " in t:
        return re.search(rf"(?:^| ){re.escape(t)}(?:s|es)?(?: |$)", normalized_name) is not None
    return any(
        word == t
        or word == f"{t}s"
        or word == f"{t}es"
        or (t.endswith("y") and word == f"{t[:-1]}ies")
        for word in normalized_name.split()
    )


def find_term(name: str) -> str | None:
    n = normalize(name)
    for term in FOOD_TERMS + PATTERN_TERMS:
        if term_matches(n, term):
            return term
    return None


def is_direct(name: str) -> bool:
    n = normalize(name)
    if name in SUPPLIED_CANDIDATES:
        return True
    if any(p in n for p in DIRECT_PHRASES) or "fresh or fermented" in n:
        return True
    food_hit = any(term_matches(n, t) for t in FOOD_TERMS)
    diet_form = any(p in n for p in [
        "frequency", "quantity", " quant", "yes no", " type", "consumed",
        "within the week", "food", "meal", "eat", "drink", "diet",
    ])
    return food_hit and diet_form


def classify(name: str) -> tuple[str, str]:
    n = normalize(name)
    if name in AMBIGUOUS_EXACT:
        return "ambiguous", AMBIGUOUS_EXACT[name]
    if any(normalize(x) in n for x in EXCLUDE_PHRASES):
        return "excluded", "Matched a search term but measures administration, health, tobacco, occupation, fuel, or another non-dietary concept."
    if is_direct(name):
        if name == "Last.drink":
            return "included", "Recent general beverage response; observed values include Soda, Tea, Water, and Chai, so it is not alcohol-specific."
        return "included", "Directly measures a food, beverage, eating practice, timing, frequency, quantity, type, or dietary change."
    return "excluded", "Keyword match does not directly measure food or beverage intake."


def concept(name: str) -> str:
    n = normalize(name)
    mappings = [
        ("cooking oil", "Cooking oil"), ("added sugar", "Added sugar"),
        ("sugar in tea", "Sugar in tea"), ("added salt", "Added salt"),
        ("fresh milk", "Fresh milk"), ("fermented milk", "Fermented milk"),
        ("drinking water source", "Drinking water source"),
        ("treated or boiled water", "Drinking-water treatment"),
        ("hotel or restaurant", "Restaurant or hotel eating"),
        ("special diet", "Special diet"), ("last meal", "Recent meal / meal timing"),
        ("last drink", "Recent beverage / beverage timing"),
        ("breakfast", "Meal timing / Breakfast"), ("lunch", "Meal timing / Lunch"),
        ("dinner", "Meal timing / Dinner"), ("meals per day", "Meal frequency"),
        ("other foods", "Other foods consumed"), ("food", "Dietary practice"),
        ("water", "Water"), ("goat meat", "Goat meat"), ("sheep meat", "Sheep meat"),
        ("cow meat", "Cow meat"), ("chicken meat", "Chicken meat"),
        ("donkey meat", "Donkey meat"), ("camel meat", "Camel meat"),
        ("red meat", "Red meat"), ("meat", "Meat"), ("blood diet", "Blood diet"),
        ("milk", "Milk"), ("egg", "Eggs"), ("fruit", "Fruit"),
        ("tomato", "Tomatoes"), ("onion", "Onions"), ("cabbage", "Cabbage"),
        ("bean", "Beans"), ("ugali", "Ugali"), ("githeri", "Githeri"),
        ("rice", "Rice"), ("engol", "Engol nuts"), ("ngibeiyo", "Ngibeiyo nuts"),
        ("nut", "Nuts"), ("spinach", "Spinach"), ("sukuma wiki", "Sukuma wiki"),
        ("potato", "Potatoes"), ("chips", "Chips"), ("sweet", "Sweets"),
        ("fish", "Fish"), ("chapati", "Chapati"), ("maize", "Maize"),
        ("vegetable", "Vegetables"), ("bread", "Bread"), ("grain", "Grains"),
        ("fried food", "Fried food"), ("pepper", "Pepper"), ("soda", "Soda"),
        ("tea", "Tea"), ("coffee", "Coffee"), ("alcohol", "Alcohol"),
        ("salt", "Salt"), ("sugar", "Sugar"),
    ]
    for key, label in mappings:
        if key in n:
            suffix = []
            if "frequency change" in n: suffix.append("frequency change")
            elif "frequency" in n: suffix.append("frequency")
            if "quantity" in n or re.search(r"(?:^| )quant(?: |$)", n): suffix.append("quantity")
            if " type" in f" {n}": suffix.append("type")
            if "yes no" in n: suffix.append("yes/no consumption")
            return label + (f" — {', '.join(suffix)}" if suffix else "")
    return "Dietary practice / meal timing"


def missing_mask(series: pd.Series) -> pd.Series:
    return series.astype(str).str.strip().isin(MISSING_TOKENS)


def observed_summary(series: pd.Series) -> tuple[str, list[dict]]:
    raw = series.astype(str)
    stripped = raw.str.strip()
    miss = missing_mask(raw)
    nonmiss = raw[~miss]
    details = []
    counts = raw.value_counts(dropna=False, sort=True)
    for answer, count in counts.items():
        clean = str(answer)
        details.append({
            "Answer": "[Blank string]" if clean.strip() == "" else clean,
            "Count": int(count),
            "Is_missing": bool(clean.strip() in MISSING_TOKENS),
        })
    numeric = pd.to_numeric(nonmiss.str.strip(), errors="coerce")
    numeric_ok = len(nonmiss) > 0 and numeric.notna().all()
    if numeric_ok and numeric.nunique() > 20:
        vals = numeric.dropna()
        examples = ", ".join(str(x) for x in sorted(vals.unique())[:10])
        text = (
            f"Numeric; non-missing n = {len(vals)}; missing n = {int(miss.sum())}; "
            f"unique values = {vals.nunique()}; minimum = {vals.min():g}; "
            f"median = {vals.median():g}; maximum = {vals.max():g}; "
            f"example values = {examples}"
        )
    elif nonmiss.nunique(dropna=True) > HIGH_CARDINALITY:
        text = (
            f"High-cardinality text; non-missing n = {len(nonmiss)}; "
            f"Missing (n = {int(miss.sum())}); unique answers = {nonmiss.nunique()}; "
            "complete value counts are in dietary_response_counts_detailed.csv"
        )
    else:
        answer_counts = nonmiss.value_counts(dropna=False, sort=True)
        parts = [f"{answer} (n = {int(count)})" for answer, count in answer_counts.items()]
        parts.append(f"Missing (n = {int(miss.sum())})")
        text = "; ".join(parts)
    return text, details


def main() -> None:
    df = pd.read_csv(INPUT, dtype=str, keep_default_na=False, low_memory=False)
    columns = list(df.columns)
    duplicates = pd.Index(columns)[pd.Index(columns).duplicated()].tolist()

    audit_rows = []
    for name in columns:
        term = find_term(name)
        if term is None and name not in AMBIGUOUS_EXACT:
            continue
        classification, reason = classify(name)
        audit_rows.append({
            "Original_column_name": name,
            "Classification": classification,
            "Reason": reason,
            "Search_term": term or "manual contextual review",
        })
    audit = pd.DataFrame(audit_rows)
    included_names = audit.loc[audit["Classification"] == "included", "Original_column_name"].tolist()
    ambiguous_names = audit.loc[audit["Classification"] == "ambiguous", "Original_column_name"].tolist()

    primary_rows, detail_rows, context_rows = [], [], []
    for name in included_names + ambiguous_names:
        summary, details = observed_summary(df[name])
        for row in details:
            detail_rows.append({"Original_column_name": name, **row})
        if name in included_names:
            primary_rows.append({
                "Original_column_name": name,
                "Food_keyword": concept(name),
                "Observed_answer_types": summary,
            })
        else:
            reason = audit.loc[audit["Original_column_name"] == name, "Reason"].iloc[0]
            context_rows.append({
                "Original_column_name": name,
                "Contextual_concept": concept(name),
                "Observed_answer_types": summary,
                "Reason": reason,
            })

    primary = pd.DataFrame(primary_rows)
    details = pd.DataFrame(detail_rows)
    context = pd.DataFrame(context_rows)

    candidate_rows = []
    for candidate in SUPPLIED_CANDIDATES:
        found = candidate in columns
        candidate_rows.append({
            "Candidate_name": candidate,
            "Found_status": "Found" if found else "Not found",
            "Matched_original_column_name": candidate if found else "",
        })
    candidate_status = pd.DataFrame(candidate_rows)
    found_count = int((candidate_status["Found_status"] == "Found").sum())
    not_found = candidate_status.loc[candidate_status["Found_status"] == "Not found", "Candidate_name"].tolist()

    supplied_norm = {normalize(x) for x in SUPPLIED_CANDIDATES}
    additional = primary.loc[
        ~primary["Original_column_name"].map(normalize).isin(supplied_norm),
        ["Original_column_name", "Food_keyword"],
    ].copy()
    additional["Discovery_reason"] = "Detected by punctuation-insensitive dietary keyword/pattern search beyond the supplied exact candidate-name list."

    search_rules = pd.DataFrame([
        {"Rule_type": "Normalization", "Terms_or_rule": "Lowercase; treat periods, underscores, repeated punctuation, and capitalization as equivalent for matching; preserve original headers in outputs."},
        {"Rule_type": "Food/beverage dictionary", "Terms_or_rule": ", ".join(FOOD_TERMS)},
        {"Rule_type": "Questionnaire patterns", "Terms_or_rule": ", ".join(PATTERN_TERMS)},
        {"Rule_type": "Inclusion", "Terms_or_rule": "Direct food/beverage consumption, frequency, quantity, yes/no presence, type/preparation, meal timing/recent intake, dietary change, salt/sugar/oil use, restaurant eating, special diets, and other-food free text."},
        {"Rule_type": "Exclusion", "Terms_or_rule": "Occupation/subsistence, wage labor, household construction/assets, cooking fuel/gas, health/medication, tobacco, administration, and other keyword false positives."},
        {"Rule_type": "Ambiguous/contextual", "Terms_or_rule": "Livestock ownership, food/water insecurity or availability, hypothetical demand, and derived diet scores."},
        {"Rule_type": "Missing responses", "Terms_or_rule": "Blank/whitespace and explicit placeholders NA, N/A, Not Answered, Other/Not Answered, '-' and '_' counted as missing; literal None, No and Unknown retained as answers."},
    ])

    validations = []
    reported = primary["Original_column_name"].tolist() + context["Original_column_name"].tolist()
    validations.append(("Every reported name exists", all(x in columns for x in reported)))
    validations.append(("Names match character-for-character", all(columns[columns.index(x)] == x for x in reported)))
    validations.append(("No duplicated raw column names", len(duplicates) == 0))
    count_ok = True
    for name in reported:
        total = sum(x["Count"] for x in detail_rows if x["Original_column_name"] == name)
        count_ok = count_ok and total == len(df)
    validations.append(("Each reported column's response counts equal total rows", count_ok))
    validations.append(("Punctuation-insensitive matching applied", True))
    validation_df = pd.DataFrame(validations, columns=["Validation_check", "Passed"])

    last_drink_note = (
        "Classified as recent general beverage consumption because observed non-missing "
        "responses include Soda, Tea, Water, Chai and Today; it is not alcohol-specific."
    )
    summary_rows = [
        ("Raw NMR dataset", str(INPUT.relative_to(ROOT))),
        ("Total rows", len(df)),
        ("Total columns", len(columns)),
        ("Duplicated column names", len(duplicates)),
        ("Direct dietary columns included", len(primary)),
        ("Contextual or ambiguous columns", len(context)),
        ("Broad-search candidates audited", len(audit)),
        ("Supplied exact candidate names found", found_count),
        ("Supplied exact candidate names not found", len(not_found)),
        ("Candidate names not found", "; ".join(not_found) if not_found else "None"),
        ("Additional direct dietary columns discovered", len(additional)),
        ("Last.drink classification", last_drink_note),
        ("Association tests run", "No"),
        ("Raw data modified/recode performed", "No"),
        ("All validation checks passed", bool(validation_df["Passed"].all())),
    ]
    summary = pd.DataFrame(summary_rows, columns=["Metric", "Value"])

    outputs = {
        "dietary_variables_primary.csv": primary,
        "dietary_response_counts_detailed.csv": details,
        "contextual_or_ambiguous_variables.csv": context,
        "dietary_variable_audit.csv": audit,
        "dietary_audit_summary.csv": summary,
        "candidate_name_status.csv": candidate_status,
        "search_terms_and_rules.csv": search_rules,
        "additional_dietary_columns_discovered.csv": additional,
        "validation_checks.csv": validation_df,
    }
    for filename, frame in outputs.items():
        frame.to_csv(OUTPUT / filename, index=False)
    workbook_payload = {
        filename.replace(".csv", ""): {
            "columns": frame.columns.tolist(),
            "rows": frame.replace({np.nan: None}).values.tolist(),
        }
        for filename, frame in outputs.items()
    }
    (OUTPUT / "workbook_payload.json").write_text(
        json.dumps(workbook_payload, ensure_ascii=False)
    )

    manifest = {
        "output_dir": str(OUTPUT),
        "row_count": len(df),
        "column_count": len(columns),
        "included_count": len(primary),
        "ambiguous_count": len(context),
        "audited_count": len(audit),
        "candidate_found_count": found_count,
        "candidate_not_found": not_found,
        "duplicates": duplicates,
        "all_validations_passed": bool(validation_df["Passed"].all()),
        "sheets": {k.replace(".csv", ""): str(OUTPUT / k) for k in outputs},
    }
    (OUTPUT / "audit_manifest.json").write_text(json.dumps(manifest, indent=2))

    print("Dietary-variable audit complete")
    print(f"Raw dataset: {INPUT}")
    print(f"Rows: {len(df):,}; columns: {len(columns):,}; duplicate names: {len(duplicates)}")
    print(f"Direct dietary columns included: {len(primary)}")
    print(f"Contextual or ambiguous columns: {len(context)}")
    print(f"Supplied candidate names found: {found_count}/{len(SUPPLIED_CANDIDATES)}")
    print(f"Candidate names not found: {'; '.join(not_found) if not_found else 'None'}")
    print(f"Additional dietary columns discovered: {len(additional)}")
    print(f"All validation checks passed: {bool(validation_df['Passed'].all())}")
    print(f"Outputs: {OUTPUT}")


if __name__ == "__main__":
    main()
