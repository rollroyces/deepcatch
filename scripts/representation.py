"""The two coverage channels this project measures, and one way to ask for one.

Why this file exists
--------------------
The repository carries one pipeline's worth of coverage features in two
configurations:

* ``per-sample-normalised`` -- the channel as the DELFI loader builds it,
  ``cn = c100 / median(c100)``. The standard CNV ratio.
* ``gc-corrected`` -- the channel with the per-bin GC-vs-coverage curve
  subtracted, fitted on the train folds.

The scripts that measure them asked for them in two different ways: the
headline script took ``--gc-correction / --no-gc-correction``, and the
eight downstream scripts took ``--representation {gc-corrected,
per-sample-normalised}``. A flag whose name says "correct" and a flag
whose name says "which channel" are not the same interface, and a
mismatch between the two is how a run ends up measured on one channel
and filed under the other.

The decision that the per-sample-normalised channel is the default -- and
the measurements behind it -- are recorded in
``docs/beachhead/GC_ARM_DECISION.md``. This module only says what the two
channels are called and how the command line resolves a request for one
of them. It holds no numbers.

The rules
---------
* one name per channel, spelled the same way everywhere: the two strings
  above, which are also the suffixes the variant's artifacts carry
  (``*_gc_corrected.json``);
* one default: ``per-sample-normalised``;
* ``--gc-correction`` is a **deprecated alias**. It still works, it warns,
  and it is not removed while a published artifact was produced with it
  -- but it can no longer be combined with a ``--representation`` that
  disagrees with it, which used to be a silent contradiction.
"""
from __future__ import annotations

# The channels, in the order they are listed in the documents.
REPRESENTATIONS = ("per-sample-normalised", "gc-corrected")

# The channel the pipeline measures on unless it is told otherwise.
DEFAULT_REPRESENTATION = "per-sample-normalised"

# The deprecated alias, and what it maps onto.
_LEGACY_FLAG = "gc-corrected"


def resolve_representation(representation=None, gc_correction=None, *,
                           source=""):
    """Resolve the channel from the two ways the CLI can ask for one.

    Parameters
    ----------
    representation:
        The value of ``--representation``, or ``None`` if the flag was
        not given.
    gc_correction:
        The value of the deprecated ``--gc-correction`` /
        ``--no-gc-correction`` flag: ``True`` for the corrected channel,
        ``False`` for the normalised one, ``None`` if the flag was not
        given.
    source:
        Where the request came from, used in the error message.

    Returns
    -------
    str
        The channel name, one of :data:`REPRESENTATIONS`.

    Raises
    ------
    ValueError
        If the two ways of asking disagree, or if the channel name is not
        one this module knows.
    """
    where = f" ({source})" if source else ""

    if representation is not None and representation not in REPRESENTATIONS:
        raise ValueError(
            f"unknown representation {representation!r}{where}; "
            f"it must be one of {', '.join(REPRESENTATIONS)}"
        )

    if gc_correction is None:
        # Only --representation was given (or neither).
        return representation or DEFAULT_REPRESENTATION

    legacy = _LEGACY_FLAG if gc_correction else "per-sample-normalised"

    if representation is None:
        # Only the deprecated flag was given.
        return legacy

    if representation != legacy:
        raise ValueError(
            f"the two ways of asking for a channel disagree{where}: "
            f"--representation says {representation} and the deprecated "
            f"--gc-correction/--no-gc-correction flag says {legacy}. "
            f"Use --representation alone."
        )

    return representation


def gc_correction_applies(representation):
    """Whether a channel is the GC-corrected one."""
    return representation == _LEGACY_FLAG
