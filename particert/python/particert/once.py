"""What was already worked out on the image in use, so that it is not done again.

The app sends every click each time one is added. What depends only on the
image and the click (its outline, the smoothed image) is kept for the last
image, by the hash of its content; the results are the same as without it.
Kept arrays are never written to.
"""

from __future__ import annotations

MOST = 2000  # results kept
LARGEST = 2 ** 24  # pixels; whole-image arrays of larger images are not kept
_last: tuple = (None, {})


def forget() -> None:
    """Drop everything kept (after changing a constant of the package, say)."""
    global _last
    _last = (None, {})


class Once:
    """``once(f, *key)(...)`` calls ``f`` the first time for that function and key."""

    def __init__(self, image_key, pixels=0):
        global _last
        last = _last  # one read: the app measures in several threads
        if last[0] != image_key:
            last = _last = (image_key, {})
        self.kept, self.large = last[1], pixels > LARGEST

    def __call__(self, f, *key, whole=False):
        def call(*args, **more):
            if whole and self.large:
                return f(*args, **more)
            k = (f, key)
            try:
                return self.kept[k]
            except KeyError:
                pass
            out = f(*args, **more)
            if len(self.kept) >= MOST:
                self.kept.clear()
            self.kept[k] = out
            return out
        return call
