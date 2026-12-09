"""
v1.0.0 timing preview for video 1 (A2-S · S-series · R4), with an Apple TTS scratch voice-over.

  04_videos/scratch_audio/cue_NN_<slug>.aiff      one clip per cue (macOS `say`, voice VOICE, RATE wpm)
  04_videos/scratch_audio/full_apple_vo.aiff      all cues joined with each cue's pause (the preview's audio)
  04_videos/voiceover_timing_sheet.md             cue, target start / end, exact Apple duration, text (teleprompter)
  04_videos/video1_useful_motors/script.md        v1.0.0 script with timestamps
  04_videos/video1_useful_motors/voiceover_cue_sheet.md   v1.0.0 cue sheet for recording the human voice-over
  04_videos/video1_apple_timing_preview.mp4       1080p60 preview, burned-in captions, scratch audio muxed in
  04_videos/video1_useful_motors/captions.srt, chapters.txt   v1.0.0 captions / chapters (timed to the preview)
  04_videos/preview_build/                        comparison chart and audio intermediates

The narration and visuals come from make_videos.video1() (Pass 16 numbers, Pass 16 Blender clips
clips/*_p16, end card with [GITHUB_URL] / [ZENODO_DOI] placeholders). Durations are measured with ffprobe.

Run:  python 04_videos/make_v1_preview.py [--audio-only]
"""
import glob
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import make_videos as M  # noqa: E402
import vidlib as V  # noqa: E402

VOICE, RATE = "Daniel", 170          # best installed English voice: no Premium/Enhanced voice or Alex installed
SCR = os.path.join(HERE, "scratch_audio")
PB = os.path.join(HERE, "preview_build")
V1 = os.path.join(HERE, "video1_useful_motors")
OUT = os.path.join(HERE, "video1_apple_timing_preview.mp4")
TITLE = "Useful motors: A2-S · S-series · R4 (v1.0.0)"


def ffdur(path):
    return float(subprocess.run(["ffprobe", "-v", "error", "-show_entries", "format=duration", "-of", "csv=p=0", path],
                                capture_output=True, text=True, check=True).stdout)


def ts(t):
    m, s = divmod(t, 60)
    return f"{int(m):02d}:{s:06.3f}"


def slug(t):
    return re.sub(r"[^a-z0-9]+", "_", t.lower()).strip("_")[:40]


def speak(segs):
    """One AIFF per cue + the joined track; sets start / speech / dur on every segment like vidlib.speak."""
    os.makedirs(SCR, exist_ok=True)
    for f in glob.glob(os.path.join(SCR, "*.aiff")) + glob.glob(os.path.join(SCR, "*.txt")):
        os.remove(f)
    t, parts = 0.0, []
    for k, s in enumerate(segs, 1):
        s.cue_file = os.path.join(SCR, f"cue_{k:02d}_{slug(s.chapter + ' ' + s.title)}.aiff")
        subprocess.run(["say", "-v", VOICE, "-r", str(RATE), "-o", s.cue_file, V.spoken(s.text)], check=True)
        d = ffdur(s.cue_file)
        hold = getattr(s, "hold", V.PAUSE)
        s.start, s.speech, s.dur, s.hold_s = t, d, d + hold, hold
        t += s.dur
        parts.append((s.cue_file, hold))
    sils = {}
    for _, hold in parts:
        if hold not in sils:
            sils[hold] = os.path.join(PB, f"silence_{hold:.2f}.aiff")
            subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-f", "lavfi", "-i", "anullsrc=r=22050:cl=mono",
                            "-t", f"{hold}", "-c:a", "pcm_s16be", sils[hold]], check=True)
    lst = os.path.join(PB, "concat.txt")
    with open(lst, "w") as f:
        for p, hold in parts:
            f.write(f"file '{p}'\nfile '{sils[hold]}'\n")
    full = os.path.join(SCR, "full_apple_vo.aiff")
    subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-f", "concat", "-safe", "0", "-i", lst,
                    "-ar", "22050", "-ac", "1", "-c:a", "pcm_s16be", full], check=True)
    return full, t


def timing_sheet(segs, full, total, mismatches):
    L = ["# Voice-over timing sheet: video 1, v1.0.0", "",
         f"Scratch voice: macOS `say -v {VOICE} -r {RATE}` (no Premium/Enhanced voice or Alex is installed; Daniel, "
         f"en_GB, matches the script's British spelling). Clips: `scratch_audio/cue_NN_*.aiff`; joined track: "
         f"`scratch_audio/full_apple_vo.aiff` ({ffdur(full):.3f} s, layout total {total:.3f} s). Durations measured "
         f"with ffprobe.", "",
         "**Start / End** are the scene boundaries in `video1_apple_timing_preview.mp4`. Each scene's speech starts at "
         "**Start**; the Apple voice needs **Apple duration**, then the picture holds for the pause "
         f"({V.PAUSE:.2f} s; the end card {segs[-1].hold_s:.1f} s). Your take should fit within **Start → End**; a "
         "slower take means the picture has to be re-timed to your recording.", "",
         "All performance values are simulated; no prototype has been built. The end card shows `[GITHUB_URL]` and "
         "`[ZENODO_DOI]` until v1.0.0 is published (set `GITHUB_URL` / `ZENODO_DOI` in `make_videos.py`).", "",
         "Every number in the narration is read from `01_specs/designs.py` (via `params.py`), the result JSONs in "
         "`02_femm/` and the CAD export in `03_cad_renders/designs/<tag>/export/`. Check against the briefed values: "
         + ("all match." if not mismatches else "differences (file values used): " + "; ".join(mismatches) + "."), "",
         "| Cue | Chapter | Scene | Start | End | Scene length | Apple duration | Words | Clip |",
         "|---|---|---|---|---|---|---|---|---|"]
    for k, s in enumerate(segs, 1):
        L.append(f"| {k} | {s.chapter} | {s.title} | {ts(s.start)} | {ts(s.start + s.dur)} | {s.dur:.3f} s | "
                 f"{s.speech:.3f} s | {len(s.text.split())} | `{os.path.basename(s.cue_file)}` |")
    L += ["", "## Teleprompter", ""]
    for k, s in enumerate(segs, 1):
        L += [f"### Cue {k}: {s.chapter}: {s.title}", "",
              f"{ts(s.start)} → {ts(s.start + s.dur)}  ·  Apple voice {s.speech:.2f} s", "", s.text, ""]
    open(os.path.join(HERE, "voiceover_timing_sheet.md"), "w").write("\n".join(L))


def cue_sheet(segs, total):
    L = ["# Voice-over cue sheet: video1_useful_motors (v1.0.0)", "",
         f"Picture: `../video1_apple_timing_preview.mp4`, 1920×1080, 60 fps, {ts(total)} long ({total:.3f} s), with the "
         f"Apple scratch voice ({VOICE}, {RATE} wpm) muxed in for timing. The captions are burned in and follow this "
         f"script. Exact per-cue Apple durations and a teleprompter view are in `../voiceover_timing_sheet.md`.", "",
         "All performance values are simulated; no prototype has been built. The end card carries the placeholders "
         "`[GITHUB_URL]` and `[ZENODO_DOI]`; set them in `make_videos.py` after publishing v1.0.0 and re-render.", "",
         "Each scene runs from **Start** to **End**. The scratch voice fills **Start → Speech end**, then the picture "
         "holds. Your take for a scene must fit before its **End**.", "",
         "| # | Chapter | Scene | Start | End | Length | Speech end (Apple) |", "|---|---|---|---|---|---|---|"]
    for k, s in enumerate(segs, 1):
        L.append(f"| {k} | {s.chapter} | {s.title} | {ts(s.start)} | {ts(s.start + s.dur)} | {s.dur:.2f} s | "
                 f"{ts(s.start + s.speech)} |")
    L += ["", "## Script by scene", ""]
    for k, s in enumerate(segs, 1):
        L.append(f"### {k}. {s.chapter}: {s.title}  ({ts(s.start)} – {ts(s.start + s.dur)})\n\n{s.text}\n")
    L += ["## Muxing your recording", "",
          "Record one continuous track (WAV, 48 kHz) that starts at 00:00.000. Replace the scratch audio with it:", "",
          "```", "ffmpeg -i video1_apple_timing_preview.mp4 -i my_voiceover.wav -map 0:v:0 -map 1:a:0 -c:v copy "
          "-c:a aac -b:a 192k -shortest -movflags +faststart video1_my_voice.mp4", "```", "",
          "If you record each scene separately, pad each take to its scene **Length** and join them in order:", "",
          "```", "ffmpeg -f concat -safe 0 -i scenes.txt -ar 48000 -ac 2 my_voiceover.wav", "```",
          "`scenes.txt` lists one `file 'scene_NN.wav'` line per scene.", ""]
    open(os.path.join(V1, "voiceover_cue_sheet.md"), "w").write("\n".join(L))


def main():
    os.makedirs(PB, exist_ok=True)
    D = M.data()
    mismatches = M.check_expected(D)
    print("expected-value check: " + ("all match" if not mismatches else "; ".join(mismatches)))
    segs = M.video1(D, PB)
    missing = [n for n in ("a2s_xray_p16", "a2s_cut_p16", "s3_cut_p16", "s3_xray_p16")
               if len(os.listdir(os.path.join(M.CLIPS, n))) < 180] if all(
        os.path.isdir(os.path.join(M.CLIPS, n)) for n in ("a2s_xray_p16", "a2s_cut_p16", "s3_cut_p16", "s3_xray_p16")) \
        else ["clips/*_p16 not rendered"]
    if missing and "--audio-only" not in sys.argv:
        raise SystemExit(f"Pass 16 clips incomplete: {missing}")
    full, total = speak(segs)
    timing_sheet(segs, full, total, mismatches)
    cue_sheet(segs, total)
    for s in segs:
        print(f"  cue {segs.index(s) + 1:2d}  {ts(s.start)}  speech {s.speech:7.3f} s  {s.title}")
    print(f"full_apple_vo.aiff {ffdur(full):.3f} s (layout {total:.3f} s)")
    if "--audio-only" in sys.argv:
        return
    V.VOICE = VOICE                                     # recorded in script.md
    V.speak = lambda _segs, _build: (full, total)       # audio already made and timed above
    V.render(segs, OUT, TITLE, PB, os.path.join(V1, "captions.srt"), os.path.join(V1, "script.md"),
             os.path.join(V1, "chapters.txt"))
    print(f"{OUT}: {ffdur(OUT):.3f} s")


if __name__ == "__main__":
    main()
