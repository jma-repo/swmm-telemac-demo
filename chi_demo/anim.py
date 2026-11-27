"""Tiny helper: save one matplotlib animation as MP4 and/or GIF."""
from pathlib import Path

from matplotlib.animation import FFMpegWriter, FuncAnimation, PillowWriter


def save_animation(fig, update, n_frames, paths, fps=12, dpi=110):
    """Call update(k) for k = 0..n_frames-1 and write each requested file.

    `update` changes the artists already on `fig` (much faster than redrawing).
    File type is picked from the extension: .mp4 (ffmpeg) or .gif (Pillow).
    """
    anim = FuncAnimation(fig, update, frames=n_frames, blit=False)
    for p in paths:
        p = Path(p)
        p.parent.mkdir(parents=True, exist_ok=True)
        if p.suffix == ".mp4":
            writer = FFMpegWriter(fps=fps, codec="libx264", extra_args=["-pix_fmt", "yuv420p"])
        else:
            writer = PillowWriter(fps=fps)
        anim.save(p, writer=writer, dpi=dpi)
        print(f"  wrote {p} ({p.stat().st_size / 1e6:.1f} MB)")
