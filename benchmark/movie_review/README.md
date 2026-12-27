# AstroTiger movie review

Build a single offline review page with Python 3.9+ and FFmpeg's `ffprobe`.
Pass one or more directories of finished movies, in order of preference.

```sh
python3 benchmark/movie_review/build.py /tmp/astrotiger-movies.html /path/to/volume_3d /path/to/mms
```

Open the generated file in a browser with H.264 playback. The player uses the
original MP4 bytes. Each movie needs a same-stem PNG poster or a
`<stem>_initial.png` poster. The builder selects the available entries from
[`catalog.json`](catalog.json) in order. Use a distinct ID matching each MP4
stem, including alternate cuts, so that annotations stay attached to the
right film. The template `review.html` needs the builder to supply the data.
Keep generated pages and media outside the source tree.

The [volume study](../volume_study.md) documents the 3D runs. The two
manufactured Euler movies show exact fields. The new ideas each link to
their scientific precedent and identify the additional work needed.

## Reviewing

Use **Insert time** to pause and add the playback position to a note.
Following [ELAN's time-linked annotation model](https://www.mpi.nl/tools/elan/docs/manual/Pref_Introduction.html),
the reference is to media time. Simulation time appears in the frames and
can advance unevenly. Decisions are optional. Select one again to clear it.

Notes and decisions stay in the current browser's local storage, keyed by
entry ID. Keep the same file path and browser profile across revisions.
File storage support varies by browser. Use **Export notes** to copy or
download the review before moving the page, clearing storage or closing a
private window. This also works if the browser blocks local storage.
The page does not send feedback anywhere.

## Reviewing revisions

Keep the original MP4s in the input folders. A revised cut has a new ID
and an `original` field that points to the earlier ID. Both cuts have
independent playback, notes and decisions. For a single new cut that
addresses two originals, `also` points to the second one.

Optionally pass `--revisions notes.json` to the builder. Supply a JSON
object mapping original IDs to requested changes, for example
`{"noh_3d":"double resolution"}`. Supplied entries start at **Revise**
only when the browser has no saved feedback for that ID. Clearing a
decision in the browser takes precedence too. These notes become part
of the offline HTML. Keep the file private when it includes feedback.
