# FET 76

![The FET 76 panel on the MPC's screen](docs/screenshot.png)

A FET compressor for Akai MPC standalone, by lolfireball. It is a modified version of
[ASP 1976](https://github.com/cloudsp-audio/asp-1976) 1.0.0 by **ClouDSP**: the same circuit model, cut down to the controls
of the pure unit, made much lighter for the MPC's processor, with a new panel.

## Controls

| Control | What it does |
|---|---|
| Input | How hard the sound is pushed into the compressor. Clockwise = more compression |
| Output | Final level. Turn it down before you turn Input up: with a lot of Input the output can get very loud |
| Attack, Release | 1 (slowest) to 7 (fastest) |
| Ratio | 4, 8, 12, 20, All (all buttons in) |
| Meter: GR | Gain reduction. The needle rests at 0 and moves left |
| Meter: +4, +8 | Output level. 0 VU is a sine at -18 dBFS (+4) or -14 dBFS (+8) |
| Meter: Off | Needle off. The sound does not change |

Both sides are always turned down together, and the model always runs at twice the sample rate.

The times under Attack and Release were measured on this model at 4:1 with a 20 dB jump, to 63 % of the change.
Higher ratios are faster, All has times of its own, and long loud passages release more slowly.

**Q-Links.** First bank: Input, Output, Attack, Release. Second bank: Ratio, Meter. On the MPC Sample the knobs are Input,
Output and Ratio, with SHIFT Attack and Release.

## What is different from ASP 1976

**New**

- Runs on a standalone MPC instead of in a DAW, with touch screen, Q-Links and MPC preset files.
- A new panel, with the knob numbers of the hardware (infinity to 0, and 1 3 5 7).

**Left out**

- Mix, input and output trims, Attack Off, Stereo Link (always linked), no ratio, A/B compare, and the oversampling
  settings (always 2x).
- 8 of the factory presets, because they need those controls. The other 33 are ClouDSP's.

**Changed in the code.** Every equation, constant and curve that is left is the original's, still in double precision.
Changed files say so in their first line; notes marked `FET 76` in the source explain the rest.

- Taken out: mono, independent channels, attack off, ratio none, trims, mix, other oversampling settings.
- `devices/1976/FastLoop.h` (new): the gain reduction loop takes two steps instead of five or more, and samples
  that only release need no square root or division.
- `FetLimiter`, `InputStage`, `LineAmp`, `SideChain`, `GainCell`: work in runs of up to 64 samples, divisions by
  constants done once.
- `DoublePair.h`, `StereoHalfband.h`: ARM vector instructions.
- A track that has gone silent, and has rung out, is skipped.

**The sound.** Compared with ClouDSP's code at the same settings, over all presets, long silences and 720 runs of random
settings, automation and damaged input, the output differs by at most -108 dB relative to the signal.

**Not confirmed on an MPC yet:** CPU use, how the needle looks in motion, and that the knobs follow a loaded preset. The
rest was tested with the SDK's host simulator.

## The needle

An MPC gives a plugin no level for its screen, so the plugin moves the needle through a parameter of its own,
"VU": at most 30 times a second, and only when the picture changes. It cannot be automated.

## Install

Standalone MPC with MPC OS 3.10.1 or later:

1. Build it (below), or take `fet-76-0.2.2-mpc.zip` from the [Releases page](https://github.com/lolfireball/fet-76/releases).
2. Copy the folder `lolfireball - VST - FET 76` into a folder named `VST2 Plugins` at the top level of a USB drive, an
   SD card or the internal drive.
3. On the MPC, open Preferences > Enhancements (Beta) and switch on Enable Enhancements and External Plugin Support.
4. The plugin is under External Plugins, as an insert effect.

After an update that changes the panel, replace the whole folder and restart the MPC. It also runs on an MPC Sample
(firmware 1.4.0 or later) as a Knob FX.

inMusic and Akai do not support third-party plugins. Save your work often.

## Build

You need Python 3.9 or later, Git, and the [MPC Plugin Builder SDK](https://github.com/inmusic-software/mpc-plugin-builder-sdk) (made with version 1.2), which fetches its
own compiler:

```
git clone https://github.com/inmusic-software/mpc-plugin-builder-sdk.git
cd mpc-plugin-builder-sdk
git apply ../fet-76/sdk-patch/knobs-follow-presets.patch
cd ../fet-76
MPC_SDK=../mpc-plugin-builder-sdk python3 build.py
python3 ../mpc-plugin-builder-sdk/tools/package.py .
```

The plugin folder is then in `build/` and a zip in `dist/`. Use this project's `build.py`, not the SDK's: the model needs C++20 and its own rounding setting.

`sdk-patch/knobs-follow-presets.patch` is a small change to the SDK's framework. Without it the sound follows a loaded
preset, but the knobs on the screen stay where they were.

## Credits

- **ClouDSP** made [ASP 1976](https://github.com/cloudsp-audio/asp-1976): the circuit model, the oversampling and the
  factory presets. The history of that project also names **.prodbt ABR**, for its README. This port starts from commit
  `69d48a7118008d7d31a10a5a9037f8a0506343de`, with [asp-framework](https://github.com/cloudsp-audio/asp-framework) at `c5c6e383ff075948556dbbfc0be988afbba89248`.
- **Laurent de Soras** wrote [HIIR](http://ldesoras.free.fr/prod.html), the oversampling filters.
- **inMusic** made the [MPC Plugin Builder SDK](https://github.com/inmusic-software/mpc-plugin-builder-sdk).
- **lolfireball**: the MPC version, the changes listed above, and the panel design.

Thank you to all of them. If you like the sound, look at the original: it has more controls and runs in a DAW as VST3
and CLAP.

## Licence

GNU Affero General Public License 3.0, see [LICENSE](LICENSE), like ASP 1976 itself. If you pass this plugin on, changed or
not, pass its source on too. Other people's code and its licences are in [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md).

This is an independent project. It is not made, sponsored or endorsed by the authors of ASP 1976, by inMusic or Akai, or by
any maker of the original hardware. "MPC" and "Akai Professional" are trademarks of inMusic Brands, Inc. "VST" is a
trademark of Steinberg Media Technologies GmbH.
