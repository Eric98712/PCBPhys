{
  "format": "pcbphys.eye/1",
  "name": "四层板表面差分激励",
  "channel": {
    "format": "pcbphys.si/1",
    "stackup": "from_board",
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
      "rise_ps": 280,
      "incident_v": 1
    },
    "name": "surface-4",
    "kicad": {
      "path": "../multilayer/boards/surface-4.kicad_pcb",
      "nets": [
        "AGG",
        "VIC"
      ],
      "reference_net": "GND",
      "clearance_mm": 2
    }
  },
  "bitrate_bps": 2500000000.0,
  "limits": {
    "min_height_v": 0.8,
    "min_width_ui": 0.95,
    "max_impedance_error_ohm": 10
  }
}
