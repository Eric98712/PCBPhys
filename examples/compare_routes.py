"""Compare two KiCad revisions and three proposed trace layouts, entirely offline."""

import json
from pathlib import Path

from pcbphys.feedback.stream import CandidateStudy

HERE = Path(__file__).resolve().parent / "coupling"


def read(name):
    return json.loads((HERE / name).read_bytes())


def compare():
    boards = CandidateStudy(read("partial-4.json"), base_dir=HERE, boards=HERE / "boards", metric="next")
    for key in ("wide", "slot"):
        yield boards.evaluate({"id": key, "board": f"partial-4-{key}.kicad_pcb"})

    # Every proposed route sees the same unknown receiver as the original design.
    routes = CandidateStudy(read("contiguous.json"), load=read("loads/band.load"))
    for line in (HERE / "candidates/sections.jsonl").read_bytes().splitlines():
        yield routes.evaluate(line)


def describe(row):
    name, status, result = row["id"], row["status"], row["result"]
    if status == "invalid":
        raise ValueError(f"{name}: {row['error']}")
    scenario = result["scenarios"][0]
    if status == "abstain":
        candidate = scenario["candidate"]
        if candidate and candidate["coordinates_mm"] is not None:
            x, y = candidate["coordinates_mm"]
            return (
                f"{name}  abstain  {', '.join(candidate['reasons'])} on "
                f"{candidate['affected_reference']} at ({x:g}, {y:g}) mm"
            )
        return f"{name}  abstain  {', '.join(result['reasons'])}"

    direction = result["metrics"]["direction"]
    if result["metric"] == "next":
        before, after = (scenario[k]["readout"]["value"] for k in ("baseline", "candidate"))
        return f"{name}  ok  NEXT {before:.3%} -> {after:.3%} ({direction})"
    return f"{name}  ok  receiver peak {direction}"


if __name__ == "__main__":
    for response in compare():
        print(describe(response))
