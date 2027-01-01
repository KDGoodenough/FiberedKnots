# Fibered Knots

Visualization of fibered knots and their monodromy.

Open [index.html](index.html) locally in a browser. The file is self-contained and works offline.

The gold curve is the knot. The blue surface is one page with that knot as its edge. Move the **Page angle** slider through 360° and the surface comes back to where it started. A loop drawn on it can end up somewhere else. This return map is called the *monodromy*.

## Using the viewer

- Click **Trefoil** at the top to choose from 13 knots and the Hopf link.
- Drag to rotate, scroll or pinch to zoom, and double-click to reset the camera.
- Press **One turn** to follow a pink loop to the next full turn. The dashed curve marks its starting position. Press again to repeat.
- On the trefoil, the loop follows its original path in reverse after three turns. The bead returns after six. Try the figure-eight to see the loop stretch and fold.
- Turn off **Track a loop** for continuous playback. With tracking on, the figure-eight supports five numerical turns and the other non-torus braid examples support three. **Replay** starts the sequence again.

With the canvas focused, use the arrow keys to rotate, + and − to zoom, R to reset the camera, and Space to play or pause.

## Development

Edit the files in [src](src) and rebuild the standalone viewer with Python 3. The geometry tests run in Node.js. Both use only standard libraries.

```sh
python3 scripts/build.py
node test/torus.js
node test/check.js
```

The tests check mesh topology, alignment with the page angle and loop transport. They also verify the trefoil reversal and count signed intersections of the figure-eight loop after repeated turns. See [the geometry notes](GEOMETRY.md) for the construction, numerical limitations and references.
