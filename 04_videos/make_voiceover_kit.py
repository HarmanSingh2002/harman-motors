"""No-voice base videos + voice-over cue sheets for the two lineup videos.
  <video>/videoN_no_voice.mp4   same 1080p60 picture (video stream copied bit-for-bit, captions burned in), no audio
  <video>/voiceover_cue_sheet.md   scene table with exact start / end / speech window, script text, mux command
Times are rebuilt from the per-segment narration files (build/seg_NN.aiff) + vidlib.PAUSE,
exactly as vidlib.render laid the picture out."""
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import make_videos as M  # noqa: E402
import vidlib as V  # noqa: E402


def ts(t):
    m, s = divmod(t, 60)
    return f"{int(m):02d}:{s:06.3f}"


def main():
    D = M.data()
    for n, (name, fn) in enumerate((("video1_useful_motors", M.video1), ("video2_reluctance_journey", M.video2)), 1):
        out = os.path.join(HERE, name)
        segs = fn(D, out)
        t = 0.0
        rows = []
        for k, s in enumerate(segs):
            d = V.duration(os.path.join(out, "build", f"seg_{k:02d}.aiff"))
            rows.append((k + 1, s.chapter, s.title, t, t + d + V.PAUSE, t + d, s.text))
            t += d + V.PAUSE
        src = os.path.join(out, f"{name}.mp4")
        dst = os.path.join(out, f"video{n}_no_voice.mp4")
        subprocess.run(["ffmpeg", "-y", "-loglevel", "error", "-i", src, "-map", "0:v:0", "-c:v", "copy", "-an",
                        "-movflags", "+faststart", dst], check=True)
        dur = float(subprocess.run(["ffprobe", "-v", "error", "-show_entries", "format=duration", "-of", "csv=p=0", dst],
                                   capture_output=True, text=True).stdout)
        L = [f"# Voice-over cue sheet: {name}", "",
             f"Picture: `video{n}_no_voice.mp4`, 1920×1080, 60 fps, {ts(dur)} long ({dur:.3f} s), no audio track. "
             f"The captions are burned in and follow the original script, so keep close to it, or ask for a caption-free "
             f"render.", "",
             "Each scene runs from **Start** to **End**. The original narration filled **Start → Speech end**, "
             f"followed by a {V.PAUSE:.2f} s pause. Your take for a scene must fit before its **End**.", "",
             "| # | Chapter | Scene | Start | End | Length | Speech end (orig.) |", "|---|---|---|---|---|---|---|"]
        for k, ch, ti, a, b, se, _ in rows:
            L.append(f"| {k} | {ch} | {ti} | {ts(a)} | {ts(b)} | {b - a:.2f} s | {ts(se)} |")
        L += ["", "## Script by scene", ""]
        for k, ch, ti, a, b, se, tx in rows:
            L.append(f"### {k}. {ch}: {ti}  ({ts(a)} – {ts(b)})\n\n{tx}\n")
        L += ["## Muxing your recording", "",
              "Record one continuous track (WAV, 48 kHz) that starts at 00:00.000. Then run:", "", "```",
              f"ffmpeg -i video{n}_no_voice.mp4 -i my_voiceover.wav -map 0:v:0 -map 1:a:0 -c:v copy -c:a aac -b:a 192k "
              f"-shortest -movflags +faststart video{n}_my_voice.mp4", "```", "",
              "If you record each scene as a separate file, pad each one to its scene **Length** and join them in order:",
              "", "```", "ffmpeg -f concat -safe 0 -i scenes.txt -ar 48000 -ac 2 my_voiceover.wav", "```",
              "`scenes.txt` lists one `file 'scene_NN.wav'` line per scene.", ""]
        open(os.path.join(out, "voiceover_cue_sheet.md"), "w").write("\n".join(L))
        print(f"{name}: {len(rows)} scenes, total {t:.3f} s, no-voice file {dur:.3f} s")


if __name__ == "__main__":
    main()
