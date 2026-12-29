"""Hand-calculated rainfall balances for irregular time intervals."""

import pytest

from ryan_hydrology.functions.hydrology.rainfall_loss_screening import LossSpec, rainfall_excess_increments


@pytest.mark.parametrize(
    ("losses", "expected_mm"),
    [
        (LossSpec(5, continuing_loss_mm_per_hour=6), (0, 0, 6.75, 0, 5)),
        (LossSpec(5, continuing_loss_mm_per_hour=6, continuing_loss_timing="full_increment"), (0, 0, 6, 0, 5)),
        (LossSpec(5, runoff_coefficient=0.4), (0, 0, 3.6, 0.4, 2.4)),
    ],
    ids=["fractional", "full-increment", "coefficient"],
)
def test_irregular_rainfall_preserves_loss_state_across_dry_and_low_intensity_bins(
    losses: LossSpec, expected_mm: tuple[float, ...]
) -> None:
    # The dry gap leaves 3 mm of IL. The 12 mm pulse consumes it in 7.5 min,
    # leaving 9 mm and either 22.5 or 30 min of continuing loss (2.25 or 3 mm).
    # Unused capacity in the 1 mm shower cannot reduce the final 6 mm pulse.
    bins = [(2.0, 5.0), (0.0, 60.0), (12.0, 30.0), (1.0, 20.0), (6.0, 10.0)]
    assert rainfall_excess_increments(bins, losses) == pytest.approx(expected_mm, abs=1e-12)


def test_fractional_loss_agrees_with_explicit_split_at_initial_loss_exhaustion() -> None:
    losses = LossSpec(3, continuing_loss_mm_per_hour=6)
    # At 24 mm/h the first 7.5 minutes exhaust IL exactly. The remaining
    # 22.5 minutes produce 18 mm/h of excess, irrespective of subdivision.
    coarse = rainfall_excess_increments([(12, 30)], losses)
    split = rainfall_excess_increments([(3, 7.5), (2, 5), (7, 17.5)], losses)
    assert split == pytest.approx((0, 1.5, 5.25))
    assert coarse == pytest.approx((6.75,))
    assert sum(split) == pytest.approx(sum(coarse))
