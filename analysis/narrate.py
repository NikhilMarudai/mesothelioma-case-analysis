"""Shared narration for the explainer videos. Voice: Kokoro "Fable" (British male), an open-source model run offline.
Model files: references/voices/kokoro/{kokoro-v1.0.onnx, voices-v1.0.bin} (from github.com/thewh1teagle/kokoro-onnx releases).
Needs the kokoro-onnx and soundfile packages. synth(text, path) writes a 16-bit mono WAV."""
import pathlib, numpy as np, soundfile as sf
_D = pathlib.Path(__file__).resolve().parent.parent / "references/voices/kokoro"
VOICE, LANG, SPEED = "bm_fable", "en-gb", 1.0
_k = None
def synth(text, path):
    global _k
    if _k is None:
        from kokoro_onnx import Kokoro
        _k = Kokoro(str(_D / "kokoro-v1.0.onnx"), str(_D / "voices-v1.0.bin"))
    s, sr = _k.create(text, voice=VOICE, speed=SPEED, lang=LANG)
    sf.write(str(path), np.asarray(s), sr, subtype="PCM_16")
