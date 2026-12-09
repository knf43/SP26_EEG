# mean f0 contour of the six versions of the experimental sentences
# usage: python stimulus_contours.py <sound folder> <textgrid folder> <output png>

import glob
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import parselmouth
from parselmouth.praat import call

# configuration
SOUND_DIR, TEXTGRID_DIR, OUTPUT = sys.argv[1:4]
STEPS = 10
PITCH_FLOOR, PITCH_CEILING = 120, 400
BLUE, ORANGE = "#2F6FA7", "#C8871F"
UNITS = ["article", "noun\nsyll. 1", "noun\nsyll. 2", "verb\nsyll. 1", "verb\nsyll. 2", "article", "object"]
CONDITIONS = {
    "a": ("1", "el dueño BUSca la llave", "nothing mismatched", 7),
    "b": ("2", "el dueño busCÓ la llave", "noun cue mismatched", 3),
    "c": ("3", "el dueño BUSCÓ la llave", "suffix mismatched", 4),
    "d": ("4", "el dueño BUSca la llave", "noun cue mismatched", 3),
    "e": ("5", "el dueño busca la llave", "suffix mismatched", 4),
    "f": ("6", "el dueño busCÓ la llave", "nothing mismatched", 7),
}
FIRST_SOURCE = {"a": BLUE, "b": BLUE, "c": BLUE, "d": ORANGE, "e": ORANGE, "f": ORANGE}


# helper functions
def read_tiers(path):
    grid = parselmouth.read(path)
    tiers = {}
    for tier in range(1, call(grid, "Get number of tiers") + 1):
        name = call(grid, "Get tier name", tier).split("_")[-1]
        intervals = []
        for i in range(1, call(grid, "Get number of intervals", tier) + 1):
            label = call(grid, "Get label of interval", tier, i).strip()
            if label:
                intervals.append((call(grid, "Get start time of interval", tier, i),
                                  call(grid, "Get end time of interval", tier, i)))
        tiers[name] = intervals
    return tiers


def split_word(word, syllables):
    inside = [s for s in syllables if s[0] >= word[0] - 1e-4 and s[1] <= word[1] + 1e-4]
    return [(word[0], inside[-1][0]), (inside[-1][0], word[1])]


def sentence_units(tiers, duration):
    words = [w for w in tiers["words"] if w[0] < duration - 0.05]
    syllables = tiers["syllables"]
    if len(words) < 5:
        return None
    last = words[-1]
    return ([words[0]] + split_word(words[1], syllables) + split_word(words[2], syllables)
            + [(words[2][1], last[0]), (last[0], min(last[1], duration))])


def contour(sound_path, textgrid_path):
    sound = parselmouth.Sound(sound_path)
    pitch = sound.to_pitch_ac(time_step=0.005, pitch_floor=PITCH_FLOOR, pitch_ceiling=PITCH_CEILING)
    time, f0 = pitch.xs(), pitch.selected_array["frequency"]
    f0[f0 == 0] = np.nan
    semitones = 12 * np.log2(f0 / 100)
    units = sentence_units(read_tiers(textgrid_path), sound.duration)
    if units is None:
        return None
    values = []
    for start, end in units:
        edges = np.linspace(start, end, STEPS + 1)
        for k in range(STEPS):
            inside = semitones[(time >= edges[k]) & (time < edges[k + 1])]
            values.append(np.nanmean(inside) if np.isfinite(inside).any() else np.nan)
    return np.array(values)


def interpolate(rows):
    filled = rows.copy()
    index = np.arange(rows.shape[1])
    for row in filled:
        voiced = np.isfinite(row)
        row[~voiced] = np.interp(index[~voiced], index[voiced], row[voiced])
    return filled


# data
contours = {}
for letter in CONDITIONS:
    rows = []
    for sound_path in sorted(glob.glob(f"{SOUND_DIR}/x_*{letter}_*.wav")):
        item = re.search(r"x_(\d+)", sound_path).group(1)
        textgrid_path = glob.glob(f"{TEXTGRID_DIR}/x_{item}{letter}_*.TextGrid")[0]
        values = contour(sound_path, textgrid_path)
        if values is not None:
            rows.append(values)
    contours[letter] = np.array(rows)

means = {letter: interpolate(rows).mean(axis=0) for letter, rows in contours.items()}
measured = {letter: np.isfinite(rows).mean(axis=0) >= 0.5 for letter, rows in contours.items()}
x = (np.arange(len(UNITS) * STEPS) + 0.5) / STEPS

# results
for letter, rows in contours.items():
    print(CONDITIONS[letter][0], len(rows), "sentences")

# plots
figure, axes = plt.subplots(2, 3, figsize=(13, 6.6), dpi=200, sharex=True, sharey=True)
for axis, letter in zip(axes.T.flat, ["a", "d", "b", "e", "c", "f"]):
    number, sentence, label, splice = CONDITIONS[letter]
    for reference, color in (("a", BLUE), ("f", ORANGE)):
        axis.plot(x, means[reference], color=color, lw=1, alpha=0.35)
    first = FIRST_SOURCE[letter]
    second = ORANGE if first == BLUE else BLUE
    for color, part in ((first, x < splice), (second, x >= splice - 0.06)):
        line = np.where(part, means[letter], np.nan)
        axis.plot(x, line, color=color, lw=1.1, ls=(0, (2, 2)))
        axis.plot(x, np.where(measured[letter], line, np.nan), color=color, lw=2.4)
    for boundary in range(1, len(UNITS)):
        axis.axvline(boundary, color="0.75", lw=0.6, ls=":")
    if splice < len(UNITS):
        axis.axvline(splice, color="k", lw=1)
    axis.set_title(f"Condition {number}, {label}", loc="left", fontsize=10, fontweight="bold")
    axis.set_xlim(0, len(UNITS))
    axis.set_xticks(np.arange(len(UNITS)) + 0.5)
    axis.set_xticklabels(UNITS, fontsize=7.5)
    axis.tick_params(axis="y", labelsize=8)
    for side in ("top", "right"):
        axis.spines[side].set_visible(False)
for axis in axes[:, 0]:
    axis.set_ylabel("F0 (semitones re 100 Hz)", fontsize=9)
figure.text(0.01, 0.005,
            "Blue, from the recording of the present sentence. Orange, from the recording of the past sentence. "
            "The black line is the splice point. Thin lines are conditions 1 and 6. Dashed parts are voiceless consonants.",
            fontsize=8.5, color="0.3")
figure.tight_layout(rect=(0, 0.03, 1, 1))
figure.savefig(OUTPUT)
