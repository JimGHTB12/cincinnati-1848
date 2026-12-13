"""World contract v8. frame(t) takes continuous seconds, no sequential state."""
from pathlib import Path
import importlib.util
_spec=importlib.util.spec_from_file_location('living_engine',Path(__file__).with_name('engine.py'))
_engine=importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_engine)
def frame(t: float):
    return _engine.sample(t)


