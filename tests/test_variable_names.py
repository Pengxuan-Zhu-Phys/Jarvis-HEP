"""The same reserved-name rules apply to YAML validation and Mapper construction."""

import pytest

from jarvishep2 import variable_names
from jarvishep2.cardload.contracts.variables import sample_namespace
from jarvishep2.feedback_return import resolve_feedback_return
from jarvishep2.mapper import MapperError, build_mapper_spec_from_config
from jarvishep2.task_validation import validate_task_config
from test_task_validation import _minimal_dynesty_config


@pytest.mark.parametrize("name", [
    "uuid", "sample_index", "status", "bucket_dir", "bucket_id", "product_list",
    "_jarvis_units", "LogL", "lambda", "True", "__debug__", "mass-shift", "2mass",
])
def test_invalid_sample_names(name):
    card = _minimal_dynesty_config()
    card["Sampling"]["Variables"][0]["name"] = name
    error, = validate_task_config(card).errors()
    assert error.path == "Sampling.Variables[0].name"
    assert name in error.message and "Rename" in error.suggestion


def test_generated_fields_only_conflict_when_active():
    sampling = {"Method": "Random", "Variables": [{"name": n} for n in
                ("chain_id", "step", "stage", "nuisance_pass", "NuisanceLogL")]}
    assert not sample_namespace({"Sampling": sampling})[1]
    sampling.update(Method="MCMC", Nuisance={"method": "Profile1D"})
    _, errors = sample_namespace({"Sampling": sampling})
    assert [e.path for e in errors] == [f"Sampling.Variables[{i}].name" for i in range(5)]
    sampling["Variables"] = [{"name": "mass"}]
    names, errors = sample_namespace({"Sampling": sampling})
    assert not errors and {"chain_id", "step", "stage", "NuisanceLogL", "nuisance_pass"} <= names


def test_external_likelihood_total_and_input_aliases():
    card = _minimal_dynesty_config(Operas={"Modules": [{
        "name": "status", "operator": "fixture.read",
        "input": [{"name": "E", "entry": "x"}],
        "output": [{"name": "LogL", "entry": "status"}],
    }]})
    assert validate_task_config(card).ok
    card["Sampling"]["LogLikelihood"] = [{"name": "term", "expression": "-x"}]
    error, = validate_task_config(card).errors()
    assert "total log likelihood" in error.message
    card["Operas"]["Modules"][0]["output"][0]["name"] = "energy"
    card["Sampling"]["LogLikelihood"][0]["name"] = "LogL"
    assert validate_task_config(card).ok


def test_target_feedback_uses_expression_names_and_respects_protocol_fields():
    sampling = {"Method": "AdaptiveBridson", "Bounds": {"target_expression": "sin(e) + E + Pi + x"}}
    assert set(resolve_feedback_return({"Sampling": sampling})["fields"]) == {"e", "x"}
    sampling["Variables"] = [{"name": "score_present"}]
    assert not sample_namespace({"Sampling": sampling})[1]
    sampling["Bounds"]["target_expression"] = "score_present"
    error, = sample_namespace({"Sampling": sampling})[1]
    assert "sampler feedback" in error.message
    sampling["FeedbackReturn"] = {"mode": "minimal", "fields": ["score_present"]}
    assert not sample_namespace({"Sampling": sampling})[1]
    sampling["FeedbackReturn"] = {"mode": " ALL "}
    assert sample_namespace({"Sampling": sampling})[1]


def test_worker_parser_conflicts_only_for_operands():
    card = _minimal_dynesty_config()
    term = {"name": "LogL", "expression": "sin(x) + E"}
    card["Sampling"]["LogLikelihood"] = [term]
    assert validate_task_config(card).ok
    term["expression"] = "beta - beta + sum"
    errors = validate_task_config(card).errors()
    assert len(errors) == 2 and all(e.code == "JV2-EXP-001" for e in errors)
    assert all(any(name in e.message for e in errors) for name in ("beta", "sum"))


def test_csv_replay_allows_archived_metadata(tmp_path):
    source = tmp_path / "scan.csv"
    source.write_text("uuid,sample_index,status,LogL,x\nabc,0,Completed,-1,0.5\n")
    sampling = {"Method": "CSV", "Bounds": {"path": str(source)}}
    names, errors = sample_namespace({"Sampling": sampling})
    assert not errors and names == {"sample_index", "status", "LogL", "x"}


def test_add_rule_from_file_without_changing_validator_or_mapper(tmp_path, monkeypatch):
    rules = tmp_path / "names.yaml"
    rules.write_text(variable_names.RULES_FILE.read_text() +
                     "\n- names: [new_marker]\n  reason: Test marker.\n")
    monkeypatch.setattr(variable_names, "RULES_FILE", rules)
    variable_names._rules.cache_clear()
    try:
        card = _minimal_dynesty_config()
        card["Sampling"]["Mapper"] = [{"name": "new_marker", "expression": "2*x"}]
        error, = validate_task_config(card).errors()
        assert error.path == "Sampling.Mapper[0].name" and "Test marker" in error.message
        with pytest.raises(MapperError, match="Test marker") as caught:
            build_mapper_spec_from_config(card)
        assert caught.value.code == error.code == "JV2-MAP-006"
    finally:
        variable_names._rules.cache_clear()
