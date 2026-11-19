"""Import a numbered script by its ID: load("F04b") returns run_factorial/F04b_*.py as a module.

A file name that starts with a letter-digit ID cannot be imported with `import`. Each script is
loaded once; its `if __name__ == "__main__"` block does not run."""
import glob
import importlib.util
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def load(script_id):
    hits = glob.glob(os.path.join(ROOT, "*", f"{script_id}_*.py"))
    if len(hits) != 1:
        raise ImportError(f"script {script_id}: expected one file, found {hits}")
    name = os.path.splitext(os.path.basename(hits[0]))[0]
    if name not in sys.modules:
        spec = importlib.util.spec_from_file_location(name, hits[0])
        module = importlib.util.module_from_spec(spec)
        sys.modules[name] = module
        spec.loader.exec_module(module)
    return sys.modules[name]
