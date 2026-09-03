"""Build the same plate from Python instead of the command line.

Use this shape when your own pipeline already knows where the DNA is, so writing a
source_sheet.csv only to read it back would be a round trip through the disk for nothing.

Run it from this folder:

    python use_from_python.py
"""

from pathlib import Path

import yaml

from echoworks.build import build
from echoworks.echo import EchoPolicy
from echoworks.job import Backbone, Job, Reaction, Tube

HERE = Path(__file__).parent


def from_the_files():
    """The same thing `echoworks build` does, in three lines."""
    from echoworks_io import read_job

    job, dropped = read_job([HERE / "source_sheet.csv"], HERE / "recipe.csv",
                            HERE / "echo.yaml", destination_plate="PCR96-1")
    return build(job, HERE / "out_from_files", "20260101T000000Z"), dropped


def from_objects():
    """No files except the config. Describe the plate yourself.

    A Job checks itself the moment you build one, so a fragment no tube carries, two tubes
    at one address or two reactions in one well are refused here rather than becoming a
    picklist that looks fine.
    """
    policy = EchoPolicy.from_mapping(yaml.safe_load((HERE / "echo.yaml").read_text()))

    job = Job(
        tubes=(Tube("frag_1a", "PLATE1", "A1", 460, 20.0),
               Tube("frag_1b", "PLATE1", "A2", 380, 20.0)),
        reactions=(Reaction("rxn1", "A1", "pVEC1", ("frag_1a", "frag_1b")),),
        backbones={"pVEC1": Backbone("pVEC1", "BsaI", 5698, 126.0)},
        policy=policy,
        destination_plate="PCR96-1")

    return build(job, HERE / "out_from_objects", "20260101T000000Z")


if __name__ == "__main__":
    written, dropped = from_the_files()
    print(f"from the files:   {len(written)} file(s) in out_from_files/")
    if dropped:
        print(f"  dropped: {sorted(dropped)}")

    written = from_objects()
    print(f"from objects:     {len(written)} file(s) in out_from_objects/")
