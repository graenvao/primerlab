from pathlib import Path

from streamlit.testing.v1 import AppTest

from src.examples import EXAMPLE_FASTA

APP = Path(__file__).resolve().parents[1] / "app.py"


def test_synthetic_example_entrypoint_and_recovery():
    at = AppTest.from_file(str(APP), default_timeout=60).run()
    assert not at.exception
    assert any(m.label == "Sequence length" and m.value == "720 bp" for m in at.metric)
    assert any(m.label == "Guides found" and m.value == "73" for m in at.metric)
    assert any(m.label == "Best heuristic" and m.value == "100.0 / 100" for m in at.metric)
    assert any(m.label == "Best heuristic" and m.value == "96.1 / 100" for m in at.metric)
    assert any("bundled synthetic example" in x.value for x in at.caption)
    at.text_area(key="sequence_text").set_value("not valid!").run()
    assert any("Input not accepted" in e.value for e in at.error)
    assert not at.exception
    at.button(key="restore_example").click().run()
    assert at.text_area(key="sequence_text").value == EXAMPLE_FASTA
    assert any(m.label == "Sequence length" and m.value == "720 bp" for m in at.metric)
    assert not at.exception
