{
  "format": "pcbphys.eye/1",
  "name": "六层板内层参考面缺口",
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
    "name": "buried-6-gap",
    "kicad": {
      "path": "../multilayer/boards/buried-6-gap.kicad_pcb",
      "nets": [
        "AGG",
        "VIC"
      ],
      "reference_net": "GND",
      "clearance_mm": 2,
      "signal_layer": "In2.Cu",
      "port_inset_mm": 3.0,
      "side_er": 3.7
    }
  },
  "bitrate_bps": 2500000000.0,
  "limits": {
    "min_height_v": 0.8,
    "min_width_ui": 0.95,
    "max_impedance_error_ohm": 10
  }
}
