// Use coordinate time. A native N128 step is 0.00765625 code units.
// All six recording schedules are integral on this scale.
const orbitScale = 100000000;

function orbitSeries(movie) {
  if (movie.width !== 1600 || movie.height !== 900) return null;
  let times = movie.orbitTimes;
  let name = movie.orbitLabel;
  if (movie.id === "black_hole_orbit" && movie.frames === 145 && movie.fps === "10/1") {
    times = Array.from({length: 145}, (_, i) => i * .153125);
    name = "Original";
  } else if (movie.id === "black_hole_orbit_n64" && movie.frames === 49 && movie.fps === "25/8") {
    times = Array.from({length: 49}, (_, i) => i * .49);
    name = "N64";
  }
  if (!name || !times || times.length !== movie.frames) return null;
  const [num, den] = movie.fps.split("/").map(Number);
  if (!(den > 0 && num > 0)) return null;
  const stamps = new Map();
  let last = -1;
  for (const [i, t] of times.entries()) {
    const tick = Math.round(t * orbitScale);
    if (!Number.isSafeInteger(tick) || Math.abs(t * orbitScale - tick) > 1e-4 || tick <= last) return null;
    stamps.set(tick, i * den / num);
    last = tick;
  }
  return {movie, name, stamps};
}

function orbitComparison(entry) {
  const series = catalog.movies.filter(m => m.id === entry.compareOrbit || m.compareOrbit === entry.compareOrbit)
    .map(orbitSeries).filter(Boolean);
  if (series.length < 2) return null;
  const box = element("details", "analysis orbits");
  box.id = "compare-" + entry.id;
  const panels = element("div", "orbit-pair");
  const choose = element("select", "orbit-runs");
  choose.setAttribute("aria-label", "Runs to compare");
  const range = element("input");
  range.type = "range";
  range.min = 0;
  range.step = 1;
  range.setAttribute("aria-label", "Matched QC-0 simulation time");
  const status = element("output");
  status.setAttribute("aria-live", "polite");
  const controls = element("div", "flex orbit-controls");
  const back = element("button", "", "←");
  const next = element("button", "", "→");
  back.setAttribute("aria-label", "Previous shared time");
  next.setAttribute("aria-label", "Next shared time");
  controls.append(choose, back, next);
  const groups = [];
  function add(label, runs) {
    const ticks = Array.from(runs[0].stamps.keys()).filter(t => runs.every(r => r.stamps.has(t)));
    if (ticks.length < 2) return;
    choose.add(new Option(label + " · " + ticks.length + " times", groups.length));
    groups.push({runs, ticks});
  }
  if (series.length > 2) add("All runs", series);
  const production = series.filter(r => r.movie.compareOrbit);
  if (production.length > 2) add("Production", production);
  const refined = production.filter(r => r.movie.orbitTimes);
  const originalFour = series.filter(r => ["Original", "N64", "N80", "N96"].includes(r.name));
  const label = runs => runs.map(r => r.name).join(" + ");
  if (refined.length > 2 && refined.length < production.length) add(label(refined), refined);
  if (originalFour.length === 4 && series.length > 4) add(label(originalFour), originalFour);
  for (let i = series.length - 1; i > 0; --i) {
    for (let j = i - 1; j >= 0; --j) {
      add(series[j].name + " + " + series[i].name, [series[j], series[i]]);
    }
  }
  if (!groups.length) return null;
  choose.hidden = groups.length === 1;
  box.append(element("summary", "", "Compare orbital runs side by side"),
             element("p", "", "Only times saved by every selected run are shown. " +
               "The coordinates and lapse scale match. The slider skips unshared frames."),
             controls, range, status, panels);

  const fine = groups.findIndex(({runs}) => runs.length === 2 &&
    runs[0].movie.id === "black_hole_orbit_n80" && runs[1].movie.id === "black_hole_orbit_n96");
  if (fine >= 0 && groups[fine].ticks.includes(1923250000)) {
    const note = element("p", "", "The mint outlines use a degree-12 fit. In N80 and N96 it first " +
      "resolves one common horizon at t = 19.66125. A separate degree-22 fit first resolves it " +
      "at t = 19.2325. The fit and sampling affect when the surface is detected.");
    const show = element("button", "compare", "View N80 + N96 at t = 19.2325 →");
    show.onclick = () => jump(fine);
    note.append(show);
    box.append(note);
  }
  const high = groups.findIndex(({runs}) => runs === refined);
  if (high >= 0 && groups[high].ticks.includes(1923250000)) {
    const note = element("p", "", "The finer runs share " + groups[high].ticks.length + " snapshots. Open each movie to see " +
      "its extra frames near merger. A missing outline means the search was unresolved.");
    const show = element("button", "compare", "Compare the finer grids at t = 19.2325 →");
    show.onclick = () => jump(high);
    note.append(show);
    box.append(note);
  }
  if (refined.some(r => r.name === "N112" && r.stamps.has(1918000000))) {
    box.append(element("p", "", "At t = 19.18 in N112, the degree-22 and degree-26 searches first " +
      "resolve a common surface. The preceding sample at t = 19.17125 was inconclusive. " +
      "The movie shows the degree-12 outlines, which appear later."));
  }
  function jump(index) {
    time = 1923250000;
    choose.selectedIndex = index;
    choose.onchange();
    range.focus({preventScroll: true});
    controls.scrollIntoView({block: "center"});
  }
  let time = 1960000000;
  let views = [];
  function draw() {
    // Chrome can complete a seek before the last frame replaces the old one.
    if (!box.open || !views.length || views.some(({video: v, presented, stamp}) =>
        (v.requestVideoFrameCallback && (presented === null || Math.abs(presented - stamp) > .001)) ||
        v.seeking || v.readyState < 2 || Math.abs(v.currentTime - stamp - .03) > .01)) return;
    for (const {video, canvas} of views) {
      canvas.getContext("2d").drawImage(video, 48, 48, 804, 804, 0, 0, 804, 804);
    }
    status.textContent = range.getAttribute("aria-valuetext") +
                         "   ·   " + (Number(range.value)+1) + " of " + (Number(range.max)+1);
  }
  function openView({movie, name, stamps}) {
    const panel = element("div");
    const canvas = element("canvas");
    canvas.width = canvas.height = 804;
    canvas.setAttribute("aria-label", name + " equatorial lapse and horizon contours");
    panel.append(element("strong", "", name), canvas);
    panels.append(panel);
    const video = document.createElement("video");
    video.muted = video.playsInline = true;
    const view = {video, canvas, stamps, presented: null, callback: null};
    if (video.requestVideoFrameCallback) {
      const arrived = (_, frame) => {
        if (!views.includes(view)) return;
        view.presented = frame.mediaTime;
        draw();
        view.callback = video.requestVideoFrameCallback(arrived);
      };
      view.callback = video.requestVideoFrameCallback(arrived);
    }
    video.onloadedmetadata = () => { video.currentTime = view.stamp + .03; };
    video.onseeked = video.onloadeddata = () => requestAnimationFrame(draw);
    video.onerror = () => { status.textContent = "Could not decode " + name + "."; };
    video.src = "data:video/mp4;base64," + byId("film-" + movie.id).textContent;
    return view;
  }
  range.oninput = () => {
    time = groups[choose.selectedIndex].ticks[Number(range.value)];
    const label = (time/orbitScale).toFixed(8).replace(/(\.\d\d\d*?)0+$/, "$1");
    range.setAttribute("aria-valuetext", "t = " + label);
    back.disabled = range.value === "0";
    next.disabled = range.value === range.max;
    status.textContent = "Loading matched frames…";
    for (const view of views) {
      view.stamp = view.stamps.get(time);
      if (view.video.readyState >= 1) view.video.currentTime = view.stamp + .03;
    }
    requestAnimationFrame(draw);
  };
  back.onclick = () => { range.stepDown(); range.oninput(); };
  next.onclick = () => { range.stepUp(); range.oninput(); };

  choose.onchange = box.ontoggle = () => {
    for (const {video, callback} of views) {
      if (callback !== null) video.cancelVideoFrameCallback(callback);
      video.onloadedmetadata = video.onseeked = video.onloadeddata = video.onerror = null;
      video.removeAttribute("src");
      video.load();
    }
    panels.replaceChildren();
    views = [];
    if (!box.open) return;
    playing?.pause();
    const {runs, ticks} = groups[choose.selectedIndex];
    range.max = ticks.length - 1;
    range.value = ticks.reduce((i, t, j) => Math.abs(t-time) < Math.abs(ticks[i]-time) ? j : i, 0);
    panels.classList.toggle("multi", runs.length > 2);
    panels.classList.toggle("wide", runs.length > 4);
    views = runs.map(openView);
    range.oninput();
  };
  return box;
}
