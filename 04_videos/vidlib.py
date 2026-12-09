"""
Small video engine for the two lineup videos (04_videos/make_videos.py).

A video is a list of Segments.  Each segment has a chapter / title, narration text
(spoken with macOS `say`), and a visual: a callable f(t, dur) -> PIL RGB image
(1920x1080).  The engine
  * speaks every segment (AIFF), measures it, joins the audio with short pauses,
  * splits the narration into caption lines timed by character count inside each
    segment's speech span (captions.srt), and burns the current line in,
  * draws header (chapter + title) and a progress bar,
  * pipes raw RGB frames to ffmpeg (h264_videotoolbox, 1080p60) and muxes the audio,
  * writes script.md with the timestamps.
"""
import math
import os
import re
import subprocess
import textwrap

from PIL import Image, ImageDraw, ImageFont

W, H, FPS = 1920, 1080, 60
BG = (247, 248, 250)
INK = (25, 25, 25)
INK2 = (102, 102, 102)
ACCENT = (35, 112, 205)
FONT_PATHS = ["/System/Library/Fonts/SFNS.ttf", "/System/Library/Fonts/Helvetica.ttc",
              "/Library/Fonts/Arial.ttf", "/System/Library/Fonts/Supplemental/Arial.ttf"]
VOICE, RATE = "Samantha", 178
PAUSE = 0.55                       # s of silence after each segment
SPOKEN = [("24/7", "twenty-four seven"), ("MIT licence", "M I T licence"), ("v1.0.0", "version 1.0.0"), ("N·m/kg", "newton metres per kilogram"), ("N·m", "newton metres"), ("×", " times "),
          ("°C", " degrees Celsius"), ("≤", "at most "), ("≥", "at least "), ("%", " percent"),
          ("A2-S", "A 2 S"), ("A2-T", "A 2 T"), ("3R", "three R"), ("3E", "three E"), ("12/8", "twelve eight"),
          ("24/16", "twenty-four sixteen"), ("kW", " kilowatts"), ("rpm", " R P M"), ("NdFeB", "neodymium"),
          ("SynRM", "synchronous reluctance motor"), ("SRM", "switched reluctance motor"), ("HVAC", "H-VAC"),
          ("Ø", "diameter "), ("kg", " kilograms"), ("mm", " millimetres")]
_FONTS = {}


def font(size, bold=False):
    key = (size, bold)
    if key not in _FONTS:
        f = None
        for p in FONT_PATHS:
            if os.path.exists(p):
                try:
                    f = ImageFont.truetype(p, size)
                    if bold:
                        try:
                            f.set_variation_by_name("Bold")
                        except Exception:
                            pass
                    break
                except Exception:
                    continue
        _FONTS[key] = f or ImageFont.load_default()
    return _FONTS[key]


def spoken(text):
    for a, b in SPOKEN:
        text = text.replace(a, b)
    return text


class Segment:
    def __init__(self, chapter, title, text, visual):
        self.chapter, self.title, self.text, self.visual = chapter, title, " ".join(text.split()), visual


def duration(path):
    out = subprocess.run(["afinfo", path], capture_output=True, text=True).stdout
    m = re.search(r"estimated duration: ([0-9.]+)", out)
    return float(m.group(1))


def speak(segs, build):
    build = os.path.abspath(build)
    os.makedirs(build, exist_ok=True)
    t = 0.0
    files = []
    for k, s in enumerate(segs):
        path = os.path.join(build, f"seg_{k:02d}.aiff")
        subprocess.run(["say", "-v", VOICE, "-r", str(RATE), "-o", path, spoken(s.text)], check=True)
        d = duration(path)
        hold = getattr(s, "hold", PAUSE)            # silence after this segment (end cards hold longer)
        s.start, s.speech, s.dur = t, d, d + hold
        t += s.dur
        files.append((path, hold))
    # join: each file + its pause of silence
    lst = os.path.join(build, "concat.txt")
    sils = {}
    for _, hold in files:
        if hold not in sils:
            sils[hold] = os.path.join(build, f"silence_{hold:.2f}.aiff")
            subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-f", "lavfi", "-i", "anullsrc=r=22050:cl=mono",
                            "-t", str(hold), sils[hold]], check=True)
    with open(lst, "w") as f:
        for p, hold in files:
            f.write(f"file '{p}'\nfile '{sils[hold]}'\n")
    wav = os.path.join(build, "narration.wav")
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-f", "concat", "-safe", "0", "-i", lst,
                    "-ar", "48000", "-ac", "2", wav], check=True)
    return wav, t


def captions(segs, max_chars=78):
    """[(start, end, text)] -- sentences split to <= 2 lines, timed by characters."""
    caps = []
    for s in segs:
        sents = re.split(r"(?<=[.!?])\s+", s.text)
        chunks = []
        for se in sents:
            lines = textwrap.wrap(se, max_chars)
            for i in range(0, len(lines), 2):
                chunks.append(" ".join(lines[i:i + 2]))
        total = sum(len(c) for c in chunks) or 1
        t = s.start
        for c in chunks:
            d = s.speech * len(c) / total
            caps.append((t, t + d, c))
            t += d
    return caps


def srt_time(t):
    h, r = divmod(t, 3600)
    m, s = divmod(r, 60)
    return f"{int(h):02d}:{int(m):02d}:{int(s):02d},{int(round((s - int(s)) * 1000)):03d}"


def write_srt(caps, path):
    with open(path, "w") as f:
        for i, (a, b, c) in enumerate(caps, 1):
            f.write(f"{i}\n{srt_time(a)} --> {srt_time(b)}\n{c}\n\n")


def write_script(segs, path, title):
    with open(path, "w") as f:
        f.write(f"# {title}\n\nNarration script with timestamps (mm:ss), voice: macOS `say` ({VOICE}).\n\n")
        last = None
        for s in segs:
            if s.chapter != last:
                f.write(f"\n## {s.chapter}\n\n")
                last = s.chapter
            m, sec = divmod(s.start, 60)
            f.write(f"**[{int(m):02d}:{int(sec):02d}] {s.title}**  \n{s.text}\n\n")


def chapters_txt(segs, path):
    out, last = [], None
    for s in segs:
        if s.chapter != last:
            m, sec = divmod(s.start, 60)
            out.append(f"{int(m):02d}:{int(sec):02d} {s.chapter}")
            last = s.chapter
    open(path, "w").write("\n".join(out) + "\n")


def overlay(im, seg, cap, progress, total_title):
    d = ImageDraw.Draw(im)
    d.rectangle([0, 0, W, 96], fill=(255, 255, 255))
    d.line([0, 96, W, 96], fill=(225, 228, 232), width=2)
    d.text((48, 18), seg.chapter.upper(), font=font(22, True), fill=ACCENT)
    d.text((48, 46), seg.title, font=font(36, True), fill=INK)
    d.text((W - 48, 30), total_title, font=font(22), fill=INK2, anchor="ra")
    if cap:
        lines = textwrap.wrap(cap, 78)
        h = 44 * len(lines) + 24
        y0 = H - 40 - h
        d.rounded_rectangle([W / 2 - 860, y0, W / 2 + 860, y0 + h], radius=14, fill=(20, 22, 26))
        for i, ln in enumerate(lines):
            d.text((W / 2, y0 + 14 + 44 * i), ln, font=font(34), fill=(255, 255, 255), anchor="ma")
    d.rectangle([0, H - 8, int(W * progress), H], fill=ACCENT)
    return im


def render(segs, out_mp4, title, build, srt_path, script_path, chapters_path, crf_bitrate="14M"):
    wav, total = speak(segs, build)
    caps = captions(segs)
    write_srt(caps, srt_path)
    write_script(segs, script_path, title)
    chapters_txt(segs, chapters_path)
    n = int(math.ceil(total * FPS))
    cmd = ["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgb24", "-s", f"{W}x{H}",
           "-r", str(FPS), "-i", "-", "-i", wav, "-c:v", "h264_videotoolbox", "-b:v", crf_bitrate,
           "-pix_fmt", "yuv420p", "-c:a", "aac", "-b:a", "192k", "-shortest", "-movflags", "+faststart", out_mp4]
    proc = subprocess.Popen(cmd, stdin=subprocess.PIPE)
    ci, si = 0, 0
    for f in range(n):
        t = f / FPS
        while si < len(segs) - 1 and t >= segs[si + 1].start:
            si += 1
        s = segs[si]
        while ci < len(caps) - 1 and t >= caps[ci][1]:
            ci += 1
        cap = caps[ci][2] if caps and caps[ci][0] <= t < caps[ci][1] else None
        im = s.visual(t - s.start, s.dur)
        if im.size != (W, H) or im.mode != "RGB":
            im = im.convert("RGB").resize((W, H))
        im = overlay(im.copy(), s, cap, t / total, title)
        proc.stdin.write(im.tobytes())
        if f % (FPS * 30) == 0:
            print(f"  {os.path.basename(out_mp4)}: {t:5.0f} / {total:.0f} s", flush=True)
    proc.stdin.close()
    proc.wait()
    return total


# ---------------------------------------------------------------- visual helpers
_CACHE = {}


def load(path, size=None):
    key = (path, size)
    if key not in _CACHE:
        im = Image.open(path).convert("RGB")
        if size:
            im.thumbnail(size, Image.LANCZOS)
        _CACHE[key] = im
    return _CACHE[key]


def canvas():
    return Image.new("RGB", (W, H), BG)


def fit_into(im, box):
    x0, y0, x1, y1 = box
    bw, bh = x1 - x0, y1 - y0
    s = min(bw / im.width, bh / im.height)
    return im.resize((max(1, int(im.width * s)), max(1, int(im.height * s))), Image.BILINEAR), s


def still(path, box=(60, 120, W - 60, H - 150), zoom=0.05):
    """Ken Burns still, slow zoom-in."""
    src = load(path, (2400, 2400))

    def f(t, dur):
        c = canvas()
        z = 1.0 + zoom * min(1.0, t / max(dur, 1e-6))
        im, _ = fit_into(src, box)
        im = im.resize((int(im.width * z), int(im.height * z)), Image.BILINEAR)
        x = (box[0] + box[2]) // 2 - im.width // 2
        y = (box[1] + box[3]) // 2 - im.height // 2
        c.paste(im, (x, y))
        return c
    return f


def clip(frame_dir, box=(60, 110, W - 60, H - 140), speed=1.0):
    files = sorted(fn for fn in os.listdir(frame_dir) if fn.endswith((".jpg", ".png")))

    def f(t, dur):
        k = int(t * FPS * speed) % len(files)
        im = Image.open(os.path.join(frame_dir, files[k])).convert("RGB")
        c = canvas()
        im, _ = fit_into(im, box)
        c.paste(im, ((box[0] + box[2]) // 2 - im.width // 2, (box[1] + box[3]) // 2 - im.height // 2))
        return c
    return f


def split(left, right, frac=0.58):
    """Two visuals side by side (each drawn full-frame, then cropped/scaled into its half)."""
    xs = int(W * frac)

    def f(t, dur):
        c = canvas()
        a = left(t, dur).resize((xs, int(H * xs / W)), Image.BILINEAR)
        c.paste(a, (0, (H - a.height) // 2 + 10))
        b = right(t, dur)
        if abs(b.width - (W - xs)) <= 8:                      # panel drawn at its own width: paste 1:1
            c.paste(b.crop((0, 0, min(b.width, W - xs), H)), (xs, 0))
        else:
            b = b.resize((W - xs, int(H * (W - xs) / W)), Image.BILINEAR)
            c.paste(b, (xs, (H - b.height) // 2 + 10))
        return c
    return f


def bullets(heading, items, accent=ACCENT, width=W, reveal=1.2):
    """Card of pros / cons lines appearing one by one: items = [(mark, text)], mark '+', '-', '•'."""
    def f(t, dur):
        c = Image.new("RGB", (width, H), BG)
        d = ImageDraw.Draw(c)
        d.text((60, 150), heading, font=font(44, True), fill=INK)
        y = 230
        for k, (mark, text) in enumerate(items):
            if t < 0.3 + k * reveal:
                break
            col = {"+": (26, 150, 80), "-": (205, 60, 50)}.get(mark, accent)
            d.ellipse([60, y + 8, 88, y + 36], fill=col)
            d.text((74, y + 22), {"+": "+", "-": "−"}.get(mark, "•"), font=font(28, True), fill=(255, 255, 255),
                   anchor="mm")
            for i, ln in enumerate(textwrap.wrap(text, int(width / 21))):
                d.text((110, y + 38 * i), ln, font=font(34), fill=INK)
            y += 38 * max(1, len(textwrap.wrap(text, int(width / 21)))) + 26
        return c
    return f


def table(headers, rows, title=None, col_w=None, highlight=None):
    def f(t, dur):
        c = canvas()
        d = ImageDraw.Draw(c)
        y0 = 150
        if title:
            d.text((W / 2, y0), title, font=font(40, True), fill=INK, anchor="ma")
            y0 += 70
        cw = col_w or [int((W - 160) / len(headers))] * len(headers)
        x = 80
        rh = 62
        d.rectangle([80, y0, 80 + sum(cw), y0 + rh], fill=(232, 238, 247))
        for j, h in enumerate(headers):
            d.text((x + 14, y0 + 16), h, font=font(28, True), fill=INK)
            x += cw[j]
        for i, row in enumerate(rows):
            if t < 0.4 + 0.5 * i:
                break
            y = y0 + rh * (i + 1)
            if highlight and i in highlight:
                d.rectangle([80, y, 80 + sum(cw), y + rh], fill=(255, 248, 230))
            d.line([80, y, 80 + sum(cw), y], fill=(225, 228, 232), width=2)
            x = 80
            for j, v in enumerate(row):
                d.text((x + 14, y + 16), str(v), font=font(29, j == 0), fill=INK)
                x += cw[j]
        return c
    return f


def overview(cards):
    """cards = [(image_path, name, role)] side by side, appearing in turn."""
    n = len(cards)

    def f(t, dur):
        c = canvas()
        d = ImageDraw.Draw(c)
        w = (W - 120) // n
        for k, (path, name, role) in enumerate(cards):
            a = min(1.0, max(0.0, (t - 0.8 * k) / 0.6))
            if a <= 0:
                continue
            x0 = 60 + k * w
            im, _ = fit_into(load(path, (1600, 1600)), (x0 + 20, 150, x0 + w - 20, 700))
            c.paste(im, (x0 + w // 2 - im.width // 2, 150 + (550 - im.height) // 2))
            d.text((x0 + w // 2, 730), name, font=font(40, True), fill=INK, anchor="ma")
            for i, ln in enumerate(textwrap.wrap(role, 34)):
                d.text((x0 + w // 2, 790 + 40 * i), ln, font=font(30), fill=INK2, anchor="ma")
        return c
    return f
