"""Lets pytest import the code in src/ when run from this folder."""
import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).parent / "src"))
