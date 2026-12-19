"""Original example hypotheses plus an explicitly DC-only published part."""

from .schema import Device


def _card(
    id,
    kind,
    package,
    params,
    band,
    source,
    exclusions,
    *,
    pins=("1", "2"),
    mounted=True,
    published=False,
    temperature=(0, 70),
    bias=(0, 3.3),
):
    return Device.model_validate(
        {
            "format": "pcbphys.device/1",
            "id": id,
            "revision": "1",
            "kind": kind,
            "package": package,
            "pins": list(pins),
            "origin": "published_nominal" if published else "illustrative",
            "reference_plane": "mounted_port" if mounted else "component_pins",
            "domain": {
                "min_hz": band[0],
                "max_hz": band[1],
                "min_temp_c": temperature[0],
                "max_temp_c": temperature[1],
                "min_bias_v": bias[0],
                "max_bias_v": bias[1],
            },
            "source": source,
            "exclusions": exclusions,
            "parameters": {k: {"low": v[0], "nominal": v[1], "high": v[2]} for k, v in params.items()},
        }
    )


def cards():
    """Construct fresh instances so a client's changes cannot contaminate a later request."""
    return [
        _card(
            "ULRG3-2512-0M50-FLFSLT",
            "dc_resistor",
            "2512",
            {"r_ohm": (0.000495, 0.0005, 0.000505)},
            (0, 0),
            "Analog Devices, Analog Dialogue (2012), Optimize High-Current Sensing Accuracy by Improving Pad Layout of Low-Value Shunt Resistors, p. 2. Only R and tolerance are sourced.",
            [
                "Solder, footprint spreading and Kelvin pickup",
                "Self-heating, TCR, inductance and ratings",
                "20 C and zero DC bias are this model's nominal reference assumptions",
            ],
            mounted=False,
            published=True,
            temperature=(20, 20),
            bias=(0, 0),
        ),
        _card(
            "example.mlcc.100n",
            "series_rlc",
            "0402",
            {"r_mohm": (6, 8, 14), "l_nh": (0.18, 0.28, 0.38), "c_nf": (65, 100, 110)},
            (1e4, 1e8),
            "Illustrative component-only effective MLCC. Supply mounting R and L explicitly.",
            ["DC-bias curve and ageing", "Material dispersion and additional resonances"],
            mounted=False,
        ),
        _card(
            "example.bulk.10u",
            "series_rlc",
            "0805",
            {"r_mohm": (10, 16, 25), "l_nh": (0.8, 1.1, 1.5), "c_nf": (4500, 10000, 10500)},
            (1e3, 5e7),
            "Illustrative mounted bulk capacitor including pad and via parasitics",
            ["Nonlinear voltage coefficient", "Higher-order resonances"],
        ),
        _card(
            "example.vrm.off",
            "series_rl",
            "module",
            {"r_mohm": (6, 8, 12), "l_nh": (1.2, 1.8, 2.4)},
            (0, 3e7),
            "Illustrative source-off series RL at board terminals",
            ["Control loop, active regulation and switching"],
            pins=("OUT", "RETURN"),
        ),
        _card(
            "example.sense.input",
            "parallel_rc",
            "receiver",
            {"r_ohm": (900000, 1000000, 1100000), "c_pf": (2, 3, 5)},
            (0, 2e11),
            "Idealized wideband parallel RC benchmark at receiver pads",
            ["Switched acquisition and kickback", "ESD, package resonance and amplifier behavior"],
            pins=("IN", "REF"),
        ),
        _card(
            "example.termination.50",
            "parallel_rc",
            "termination",
            {"r_ohm": (49.5, 50, 50.5), "c_pf": (0.1, 0.2, 0.4)},
            (0, 2e11),
            "Idealized passive 50 ohm load and pad capacitance",
            ["Lead inductance and distributed effects"],
        ),
    ]


def catalog():
    return {"format": "pcbphys.catalog/1", "models": [item.model_dump() for item in cards()]}


def lookup(key):
    items = {item.id: item for item in cards()}
    if isinstance(key, str):
        if key not in items:
            raise ValueError("Unknown model. Use --catalog or supply a pcbphys.device/1 object")
        return items[key]
    device = Device.model_validate(key.model_dump() if isinstance(key, Device) else key)
    if device.id in items and device != items[device.id]:
        raise ValueError("Use a distinct ID for a modified built-in model")
    return device
