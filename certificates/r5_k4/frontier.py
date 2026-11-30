"""Signed cubic and shadow exclusions for a conditioned book."""
from functools import cache
from math import comb


def pairs(count):
    return count * (count - 1) // 2


def cube_cap(count, edges, positive, cube):
    """Bound signed triangles using balanced degrees and open wedges."""
    degree, extra = divmod(2 * edges, count)
    wedges = count * pairs(degree) + extra * degree
    missing = pairs(count) - edges
    return min(positive, cube, 2 * positive - 2 * wedges + 8 * missing)


@cache
def envelope(width, count, maximum_book, star):
    if not count:
        return {0: 0}
    result = {}
    for book in range(1, min(count, maximum_book) + 1):
        for edges, cube in first(width, count, book, star).items():
            result[edges] = max(result.get(edges, cube), cube)
    return result


@cache
def first(width, count, book, star):
    """Map each possible edge count to a cubic upper bound at this book length."""
    if book == 1:
        return {0: 0}
    outside = count - book
    internal_pairs = pairs(book)
    max_edges = min(
        width * count * (book - 1) // 2,
        width * count * (star - 1) // (2 * (width - 1)),
    )
    result = {}
    for edges, cube in envelope(width, outside, book, star).items():
        max_hits = min(
            2 * outside,
            (width - 1) * book * (book - 1),
            2 * ((width - 1) * (star - book) // (width - 2)),
            max_edges - internal_pairs - edges,
        )
        for hits in range(max_hits + 1):
            total = internal_pairs + edges + hits
            mixed = 3 * min(2 * edges, (book - 2) * hits) - 6 * max(0, hits - outside)
            upper = cube_cap(
                count, total, 2 * (book - 2) * total, 6 * comb(book, 3) + cube + mixed
            )
            result[total] = max(result.get(total, upper), upper)
    return result

