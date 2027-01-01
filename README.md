# Fibered Knots

Visualization of fibered knots and their monodromy.

Open [index.html](index.html) locally in a browser. The file is self-contained and works offline.

The gold curve is the knot. The blue surface is one page with that knot as its edge. After one turn the surface comes back to where it started. A loop drawn on it can end up somewhere else. This return map is called the *monodromy*.

## Using the viewer

- Click **Trefoil** at the top to choose from 13 knots and the Hopf link.
- Drag to rotate, scroll or pinch to zoom, and double-click to reset the camera.
- By default, the pink loop makes one turn when you open the viewer or choose a new knot. The dashed curve marks its starting position. Press **Play** for another turn or drag the slider to scrub. If your device requests reduced motion, press **Play** to start.
- On the trefoil, the loop follows its original path in reverse after three turns. The bead returns after six. Try the figure-eight to see the loop stretch and fold.
- Select **Repeat** for continuous playback. With **Track a loop** on, the figure-eight supports five numerical turns and the other non-torus braid examples support three. **Replay** starts the sequence again. Turn tracking off to continue past these limits.
- Loop tracking starts on and contour lines start off. You can toggle them independently.

With the canvas focused, use the arrow keys to rotate, + and − to zoom, R to reset the camera, and Space to play or pause.

## Development

Edit the files in [src](src) and rebuild the standalone viewer with Python 3. The geometry tests run in Node.js. Both use only standard libraries.

```sh
python3 scripts/build.py
node test/torus.js
node test/check.js
```

The tests check mesh topology, alignment with the page angle and loop transport. They also verify the trefoil reversal and count signed intersections of the figure-eight loop after repeated turns. See [the geometry notes](GEOMETRY.md) for the construction, numerical limitations and references.
