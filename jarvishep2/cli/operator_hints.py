"""CLI-only static evidence. Never import a callable named in a task card."""

from collections.abc import Mapping
from difflib import get_close_matches

from jarvishep2.operas_units import enabled, entry_pointer, pointer_token, specs


def check_bindings(config, report, *, strict):
    """Unit metadata can describe a subset of outputs. Flag mismatches for review."""
    from jarvishep2.task_validation import issue

    card = getattr(config, "raw_task_card", config)
    operas = card.get("Operas")
    modules = operas.get("Modules") if isinstance(operas, Mapping) else None
    if not isinstance(modules, list):
        return []
    try:
        from jarvis_operas import get_global_operas_registry
        from jarvis_operas.errors import OperatorNotFound
        registry = get_global_operas_registry()
    except (ImportError, RuntimeError):
        registry = None
    evidence = []
    for i, module in enumerate(modules):
        if not isinstance(module, Mapping) or not isinstance(module.get("operator"), str):
            continue
        name = module["operator"]
        base = f"Operas.Modules[{i}]"
        row = {"operator": name, "path": base, "status": "unverified",
               "info_argv": ["Jarvis", "operas", "info", name, "--json"]}
        evidence.append(row)
        try:
            declaration = registry.get(name) if registry is not None else None
        except (OperatorNotFound, LookupError):
            declaration = None
        except Exception as exc:
            # A lookup failure is not evidence that a Python path is invalid.
            row["note"] = f"Registry lookup failed ({type(exc).__name__}). Verify the name independently."
            continue
        if declaration is None:
            row.pop("info_argv")
            row["list_argv"] = ["Jarvis", "operas", "list", "--json"]
            row["note"] = ("Registry lookup unavailable." if registry is None else
                           "No registered match. Check spelling or confirm a Python import path independently.")
            if registry is not None:
                matches = get_close_matches(name, registry.list(), n=3, cutoff=0.65)
                if matches:
                    row["candidates"] = matches
                    row["candidate_argv"] = [["Jarvis", "operas", "info", match, "--json"] for match in matches]
                    row["note"] += f" Similar registered names: {', '.join(matches)}."
            continue
        contract = declaration.metadata.get("unit_contract")
        outputs = contract.get("outputs") if isinstance(contract, Mapping) else None
        if not isinstance(outputs, Mapping) or not outputs:
            row["note"] = "Registered, without declared output pointers. Verify the returned mapping."
            continue
        row.update(status="declared", output_pointers=sorted(outputs))
        for j, binding in enumerate(specs(module, "output")):
            if not isinstance(binding, Mapping):
                continue
            key = binding.get("entry", binding.get("name"))
            if not isinstance(key, str) or (not key and enabled(module)):
                continue
            try:
                pointer = (entry_pointer(key) if enabled(module) else
                           "/" + "/".join(pointer_token(part) for part in key.split(".")))
            except ValueError:
                continue
            if pointer in outputs:
                continue
            row["status"] = "undeclared_entry"
            report.add(issue(
                "error" if strict else "warning", "JV2-OPR-003", f"{base}.output[{j}].entry",
                f"{name!r} does not declare {key!r} in its output metadata. "
                f"Declared pointers: {', '.join(sorted(outputs))}.",
                suggestion="Inspect operator_checks.info_argv. Without units use a dot path for entry "
                           "(for example, z for /z). The output name is the local alias. Metadata may be incomplete.",
            ))
    return evidence
