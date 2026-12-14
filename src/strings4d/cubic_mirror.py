"""Space-group rotations for the toroidal mirror of the nine-cubic model."""

from itertools import product
from typing import NamedTuple


class Holonomy(NamedTuple):
    """Three phases in thirds and the exchange of the first two tori."""

    first: int
    second: int
    third: int
    exchange: int

    def compose(self, other: "Holonomy") -> "Holonomy":
        first, second = other[:2]
        if self.exchange:
            first, second = second, first
        return Holonomy(
            (self.first + first) % 3,
            (self.second + second) % 3,
            (self.third + other.third) % 3,
            self.exchange ^ other.exchange,
        )

    def inverse(self) -> "Holonomy":
        first, second = self[:2]
        if self.exchange:
            first, second = second, first
        return Holonomy(-first % 3, -second % 3, -self.third % 3, self.exchange)

    def centralizer(self) -> tuple["Holonomy", ...]:
        return tuple(h for h in ELEMENTS if self.compose(h) == h.compose(self))

    @property
    def order(self) -> int:
        if self.exchange:
            return 6 if self.third else 2
        return 3 if any(self[:3]) else 1


ELEMENTS = tuple(
    Holonomy(a, b, (-a - b) % 3, exchange)
    for a, b, exchange in product(range(3), range(3), range(2))
)

IDENTITY = Holonomy(0, 0, 0, 0)

CLASS_REPRESENTATIVES = (
    IDENTITY,
    Holonomy(1, 1, 1, 0),
    Holonomy(2, 2, 2, 0),
    Holonomy(1, 2, 0, 0),
    Holonomy(2, 0, 1, 0),
    Holonomy(0, 1, 2, 0),
    Holonomy(0, 0, 0, 1),
    Holonomy(1, 1, 1, 1),
    Holonomy(2, 2, 2, 1),
)
