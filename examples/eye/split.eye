{
  "format": "pcbphys.eye/1",
  "name": "参考面缺口拒算",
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
      "model": "lossless"
    },
    "reference_ohm": 50,
    "sweep": {
      "start_hz": 0,
      "stop_hz": 6000000000,
      "points": 301
    },
    "edge": {
      "rise_ps": 70,
      "incident_v": 1
    },
    "name": "20 mm narrow section over a ground slot",
    "kicad": {
      "path": "../si/boards/split.kicad_pcb",
      "nets": [
        "SIG"
      ],
      "reference_net": "GND",
      "clearance_mm": 2
    },
    "settings": {
      "extent_h": 96
    }
  },
  "bitrate_bps": 5000000000.0,
  "limits": {
    "min_height_v": 0.95,
    "min_width_ui": 0.99,
    "max_impedance_error_ohm": 10
  }
}
