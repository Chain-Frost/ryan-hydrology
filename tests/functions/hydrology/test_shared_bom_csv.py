"""Read the same retained source for nested storms and rainfall loss screening."""

from pathlib import Path

from ryan_hydrology.bom_ifd import read_bom_ifd_csv
from ryan_hydrology.functions.hydrology.nested_storm_sources import read_bom_source
from ryan_hydrology.functions.hydrology.rainfall_loss_screening import LossSpec, screen_bom_ifd, screen_bom_ifd_csv


def test_shared_bom_csv(tmp_path: Path) -> None:
    path = tmp_path / "synthetic.csv"
    path.write_text(
        "IFD Design Rainfall Intensity (mm/h)\nDuration,Duration in min,1%,2%\n30 min,30,10,8\n1 hour,60,7,5\n",
        encoding="utf-8",
    )
    table = read_bom_ifd_csv(path)
    assert read_bom_source(path) == table
    losses = {"1%": LossSpec(6, continuing_loss_mm_per_hour=0)}
    result = screen_bom_ifd_csv(path, losses_by_aep=losses, aeps=["1%"])
    assert result == screen_bom_ifd(table, losses_by_aep=losses, aeps=["1%"])
    assert result[0].excess_mm == 0
    assert result[1].excess_mm is None
