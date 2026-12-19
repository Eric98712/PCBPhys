"""Machine-readable shape contract. Cross-field invariants are checked in Python."""

from __future__ import annotations

from .schema import Job


def report_schema() -> dict:
    def arr(item):
        return {"type": "array", "items": item}

    def obj(**fields):
        return {
            "type": "object",
            "required": list(fields),
            "properties": fields,
            "additionalProperties": False,
        }

    def mapping(item):
        return {"type": "object", "additionalProperties": item}

    def ref(name):
        return {"$ref": "#/$defs/" + name}

    def nullable(item):
        return {"anyOf": [item, {"type": "null"}]}

    text, num, flag = {"type": "string"}, {"type": "number"}, {"type": "boolean"}
    unsigned = {"type": "integer", "minimum": 0}
    sha = {"type": "string", "pattern": "^[0-9a-f]{64}$"}
    source = Job.model_json_schema()
    props = source["properties"]
    spec = obj(
        **{
            k: v
            for k, v in props.items()
            if k not in {"name", "copper", "ports", "observations", "kicad"}
        }
    )
    kv = mapping(num)
    vector = arr(num)
    matrix = arr(vector)
    interval = {**vector, "minItems": 2, "maxItems": 2}
    kind = {"enum": ["via", "resistor"]}
    link = {"id": text, "kind": kind, "layers": nullable(arr(text))}
    case = obj(
        id=text,
        currents_a=kv,
        port_v=kv,
        observation_v=kv,
        observation_sign_resolved=mapping(flag),
        kelvin=mapping(
            obj(
                resistor=text,
                branch_a=num,
                reference_ohm=num,
                reference_v=num,
                error_v=num,
                error_sign_resolved=flag,
                error_ohm=nullable(num),
                relative_error=nullable(num),
            )
        ),
        links=arr(
            obj(**link, current_a=num, voltage_v=num, loss_w=num, nonuniform_loss_w=nullable(num))
        ),
        layer_loss_w=kv,
        interface_loss_w=kv,
        input_power_w=num,
        dissipated_w=num,
        power_residual_w=num,
        mesh_check={
            "type": "object",
            "required": ["passed", "violations"],
            "properties": {"passed": flag, "violations": arr(text), "observation_change_v": kv},
        },
    )
    case["properties"]["power_interval_w"] = interval
    provenance = obj(
        geometry_sha256=sha,
        protocol_sha256=sha,
        input_sha256=sha,
        code_sha256=sha,
        version=text,
        python=text,
        numpy=text,
        scipy=text,
        shapely=text,
        geos=text,
    )
    provenance["properties"]["kicad_sha256"] = sha
    provenance["properties"]["backend"] = {"type": "string", "pattern": "^cpp17/core1:[0-9a-f]{64}$"}
    checks = obj(
        initial_matrix_residual_a=num,
        iterative_refinements=unsigned,
        max_kcl_a_per_unit_a=num,
        max_power_mismatch_normalized=num,
        max_reciprocity_mismatch_normalized=num,
        min_symmetric_eigenvalue_ohm=num,
        min_driving_resistance_ohm=num,
        passed=flag,
    )
    checks["properties"]["min_normalized_power_increment"] = num
    level = obj(
        max_edge_mm=num,
        mesh_nodes=unsigned,
        triangles=unsigned,
        wall_triangles=unsigned,
        wall_internal_nodes=unsigned,
        unknowns=unsigned,
        physical_components=unsigned,
        driven_components=unsigned,
        matrix_nnz=unsigned,
        copper_area_mm2=num,
        unit_drives=unsigned,
        checks=checks,
        changes=mapping(
            obj(
                max_abs_change=num,
                absolute_tolerance=num,
                worst_margin_index=arr(unsigned),
                change_at_index=num,
                limit_at_index=num,
                passed=flag,
            )
        ),
        interfaces=mapping(obj(transfer_length_mm=num, max_local_edge_mm=num, passed=flag)),
    )
    bounds = {
        "oneOf": [
            obj(available={"const": False}, reason=text),
            obj(
                available={"const": True},
                method={"const": "potential_stream_p1"},
                scope=text,
                lower_power_matrix_ohm=matrix,
                upper_power_matrix_ohm=matrix,
                z_entry_lower_ohm=matrix,
                z_entry_upper_ohm=matrix,
                diagonal_gap_ohm=vector,
                diagonal_gap_relative=vector,
                roundoff_padding_ohm=vector,
                passed=flag,
            ),
        ]
    }
    quality = obj(
        resolution_screen=obj(
            passed=flag,
            findings=arr(obj(kind=text, layer=text, id=text, feature=text, size_mm=num, limit_mm=num)),
        ),
        passed=flag,
        reasons=arr(text),
        levels={**arr(level), "minItems": 1},
        flux_indicator=obj(
            per_port=vector,
            max=num,
            limit=num,
            passed=flag,
            worst_edge=nullable(
                obj(
                    layer_index=unsigned,
                    net=text,
                    endpoints_mm=matrix,
                    port_index=unsigned,
                    contribution=num,
                )
            ),
        ),
        variational_bounds=bounds,
        surface_gap_screen=obj(
            abstain_at_or_below=num,
            warn_at_or_below=num,
            findings=arr(
                obj(
                    contacts=arr(text),
                    net=text,
                    layer=text,
                    gap_mm=num,
                    gap_over_thickness=num,
                    abstain=flag,
                )
            ),
            passed=flag,
        ),
    )
    response = obj(
        format={"const": "pcbphys.dc.result/1"},
        name=text,
        status={"enum": ["ok", "abstain"]},
        scope={"const": "isothermal_ohmic_dc"},
        hardware_validation={"const": "not_established"},
        provenance=provenance,
        specification=spec,
        ports=props["ports"],
        observations=props["observations"],
        z_ohm=matrix,
        h_ohm=matrix,
        mesh_delta=nullable(obj(z_ohm=matrix, h_ohm=matrix, kelvin_error_ohm_per_drive=mapping(vector))),
        links=arr(
            obj(**link, resistance_ohm=num, model={"enum": ["axial", "lumped", "shell"]}, a_per_a=vector)
        ),
        kelvin_error_ohm_per_drive=mapping(vector),
        quality=quality,
        warnings=arr(text),
        cases={**arr(ref("CaseResult")), "minItems": 1},
        result_sha256=sha,
    )
    return {
        "$schema": "https://json-schema.org/draft/2020-12/schema",
        "title": "PCBPhys DC result v1",
        "$defs": {**source["$defs"], "CaseResult": case},
        **response,
        "if": {"properties": {"status": {"const": "ok"}}},
        "then": {
            "properties": {
                "quality": {
                    "properties": {
                        "passed": {"const": True},
                        "levels": {"minItems": 2},
                        "reasons": {"maxItems": 0},
                    }
                },
                "mesh_delta": {"type": "object"},
            }
        },
        "else": {
            "properties": {
                "quality": {"properties": {"passed": {"const": False}, "reasons": {"minItems": 1}}}
            }
        },
    }
