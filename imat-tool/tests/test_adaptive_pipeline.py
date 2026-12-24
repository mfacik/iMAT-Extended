"""Optional Windows/installed-environment integration test (MOCK, not science)."""

from pathlib import Path
import os
import shutil
import sys
import tempfile

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]

if __name__ == "__main__":
    os.environ["IMAT_ALLOW_MOCK"] = "1"
    os.environ["IMAT_MODEL"] = str(
        ROOT / "model" / "Human-GEM-1.12.0.xml"
    )

    sys.path.insert(0, str(ROOT))

    from expression_only_workflow import solve_two_parts
    from imat_core import RunContext

    example = ROOT / "example_results" / "expression_only" / "run_001"
    groups = pd.read_csv(
        example / "worker_sample_groups.tsv",
        sep="\t"
    )

    matrices, summaries = [], []

    with tempfile.TemporaryDirectory(prefix="imat_pool_test_") as folder:
        for limit in (1, 4):
            output = Path(folder) / f"limit_{limit}" / "run_001"
            output.mkdir(parents=True)

            for name in (
                "reaction_scores.tsv",
                "expression_cutoffs.tsv",
                "worker_sample_groups.tsv",
            ):
                shutil.copy2(example / name, output / name)

            matrix, summary = solve_two_parts(
                output,
                groups,
                "MOCK",
                ctx=RunContext(),
                workers=limit,
            )

            matrices.append(matrix)
            summaries.append(summary.reset_index(drop=True))

        pd.testing.assert_frame_equal(matrices[0], matrices[1])
        pd.testing.assert_frame_equal(summaries[0], summaries[1])

    print("PASS: MOCK reaction activity and summaries agree at both worker limits.")
    print("This is a scheduler integration test, not scientific validation.")