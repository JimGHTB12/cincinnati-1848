"""One Film provider. Bind the already loaded living_city._engine once."""
import numpy as np

_engine = None
_grip = None


def bind(engine, grip_curves=None):
    """Pass the optional bound uncanny_life.grip_curves function itself."""
    global _engine, _grip
    if grip_curves is not None and not callable(grip_curves):
        raise TypeError("grip_curves must be a callable or None")
    if not all(callable(getattr(engine, name, None))
               for name in ("human_curves_at", "equine_curves")):
        raise TypeError("living_city engine must expose human_curves_at and equine_curves")
    if _engine is not None and engine is not _engine:
        raise RuntimeError("organic_sheen is already bound to another actor")
    if _grip is not None and grip_curves is not _grip:
        raise RuntimeError("organic_sheen is already bound to another hand")
    _engine, _grip = engine, grip_curves


def _join(human, horse, grip=None):
    # The actor owns only cubic controls. Film derives axial distances using
    # the middle shutter sample, splitting disconnected strands at each root.
    streams = []
    count = 0
    for data, low, high in ((human, 42, 44), (horse, 45, 45), (grip, 44, 44)):
        if data is None:
            continue
        n = len(data["points"])
        starts = data["starts"]
        k = len(starts)
        if not k and not n:
            continue
        kind = data["kinds"]
        if (np.asarray(data["basis"]).item() != "cubic" or "axial" in data
                or min(n, k) == 0 or n + count > 2147483647
                or data["points"].shape != (n, 3) or data["radii"].shape != (n,)
                or starts.shape != (k,) or starts.dtype != np.int32
                or int(starts.min()) < 0 or int(starts.max()) + 3 >= n
                or data["colors"].shape != (k, 3) or kind.shape != (k,)
                or kind.min() < low or kind.max() > high):
            raise ValueError("invalid actor cubic stream for kinds %d..%d" % (low, high))
        streams.append(data)
        count += n
    if not streams:
        return None
    # Concatenation also takes private copies before the next shutter sample.
    out = {key: np.concatenate([s[key] for s in streams])
           for key in ("points", "radii", "starts", "colors", "kinds")}
    out["basis"] = np.array("cubic")
    point_offset = segment_offset = 0
    for s in streams:
        end = segment_offset + len(s["starts"])
        if point_offset:
            out["starts"][segment_offset:end] += point_offset
        point_offset += len(s["points"])
        segment_offset = end
    return out


def curves(t):
    if _engine is None:
        raise RuntimeError("call organic_sheen.bind(living_city._engine) before curves")
    t = float(t)
    if not np.isfinite(t):
        raise ValueError("expected finite seconds")
    return _join(_engine.human_curves_at(t), _engine.equine_curves(t),
                 _grip(t) if _grip is not None else None)
