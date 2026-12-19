{
  "format": "pcbphys.eye/1",
  "name": "高码率闭眼示例",
  "channel": {
    "format": "pcbphys.si/1",
    "stackup": {
      "kind": "microstrip",
      "height_mm": 0.2,
      "thickness_mm": 0.035,
      "er": 4.2,
      "source": "Nominal SI test coupon, no mask or dielectric tolerance included"
    },
    "loss": {
      "model": "broadband",
      "rho_ohm_m": 1.724e-08,
      "faces": 1,
      "return_factor": 0.5,
      "tan_delta": 0.015,
      "reference_hz": 1000000000,
      "low_hz": 100000,
      "high_hz": 1000000000000,
      "source": "Illustrative smooth copper and dielectric values. Not fitted to bench data."
    },
    "reference_ohm": 50,
    "sweep": {
      "start_hz": 0,
      "stop_hz": 6000000000,
      "points": 301
    },
    "edge": {
      "rise_ps": 180,
      "incident_v": 1
    },
    "name": "100 mm microstrip with illustrative material loss",
    "segments": [
      {
        "length_mm": 100,
        "width_mm": 0.4
      }
    ],
    "settings": {
      "extent_h": 96
    }
  },
  "bitrate_bps": 10000000000.0,
  "limits": {
    "min_height_v": 0.65,
    "min_width_ui": 0.95,
    "max_impedance_error_ohm": 10
  }
}
