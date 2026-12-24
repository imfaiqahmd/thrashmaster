# Thrashmaster

Mix clean-up and mastering for thrash metal, in the browser. Open an MP3 or WAV, compare your mix with the master, save the result. Songs are never uploaded: all the audio work happens on your own device.

## Use it

Open `index.html` in a browser. It needs an internet connection for the fonts and the MP3 encoder.

## What it does, in order

1. Cuts rumble and ringing notes
2. Holds down palm-mute boom and harsh fizz only when they jump out
3. Moves the low end to the centre
4. Shifts the tone toward a metal target, or toward a reference song you open
5. Brings the vocals forward
6. Lifts drum hits and widens the guitars
7. Squeezes four bands separately for density
8. Compression, soft clipping and a limiter

## Files

- `index.html`: the page
- `dsp.js`: all the audio processing
- `test.js`: checks loudness and peaks, run with `node test.js`

## Good to know

The built-in tone target is an estimate from published advice, not a measurement of metal records. For the best result, export a WAV from Cubase with nothing on the master channel, peaking around -6 dB.
