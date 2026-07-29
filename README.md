# FRET Geometry Explorer

An interactive explainer for the geometric correction that flexible dye linkers
impose on a FRET measurement.

**Live site: https://cabb99.github.io/fret-corrections/**

For two fixed dyes, a single donor-acceptor distance `r` sets the transfer
efficiency through `E(r) = 1/[1 + (r/R0)^6]`. A flexible linker breaks that
one-to-one relation: even with the attachment points held fixed, each dye
explores a three-dimensional region, so one anchor separation produces a
distribution of dye-dye distances. Because `E(r)` is strongly nonlinear,
evaluating it at the mean distance is not the same as averaging it over the
distribution. This site computes the latter and shows how far apart the two
answers are.

## What it does

- Two dye-position models: a **solid sphere** and a **Gaussian shell**, each
  isotropic about its attachment point.
- The corrected response `<E>(D)` plotted against the naive point-dye curve.
- A draggable spatial view showing the local transfer propensity of each
  allowed dye position.
- A pair-distance histogram from 6500 quasi-random (Halton) position pairs.
- A self-check: the quasi-random estimate is compared against a semi-analytical
  quadrature of the same integral, and the run passes only if the two agree to
  better than 0.5 percentage points.

The angular part of the integral is done analytically; deterministic quadrature
is applied only over the radial coordinates and the orientation cosine. The
quasi-random sampling is a separate, independent calculation used to produce the
distance histogram and to validate the reduced integral.

### Assumptions

Donor and acceptor positions are independent, each distribution is isotropic
about its attachment point, and both dyes use the same radial model. `R0` is
taken to contain the orientational factor, so `kappa^2` is not integrated separately.
Excluded volume and dye-surface interactions are **not** modelled - see
`Related approaches` in the site for AV/ACV methods that do.

## Running it locally

Requires Node.js `>=22.13.0`.

```bash
npm install
npm run dev          # development server at http://localhost:3000
```

To check a production build the way GitHub Pages will actually serve it - from a
repository subpath, which is where path bugs show up:

```bash
PAGES_BASE_PATH=/fret-corrections npm run build
PAGES_BASE_PATH=/fret-corrections npm run preview
# http://localhost:4173/fret-corrections/
```

Without `PAGES_BASE_PATH` the build is rooted at `/`, which is fine for a quick
look but will not catch a missing path prefix.

| Command | What it does |
| --- | --- |
| `npm run dev` | Development server with hot reload |
| `npm run build` | Static export into `out/` |
| `npm run preview` | Serve `out/` locally, honouring `PAGES_BASE_PATH` |
| `npm test` | Build, then assert the export is deployable |
| `npm run lint` | ESLint |

## Deployment

Pushing to `main` triggers [`.github/workflows/deploy-pages.yml`](.github/workflows/deploy-pages.yml),
which builds the static export, runs the tests against it, and publishes to
GitHub Pages. The workflow enables Pages on first run and derives the path
prefix from the Pages API, so there is nothing to configure by hand.

The site is a fully client-side React app exported to static HTML - every
calculation runs in the browser, and there is no server, database, or API.

## Layout

```
app/         page.tsx (the whole application), layout.tsx, globals.css
public/      favicon
scripts/     preview.mjs - dependency-free static server for out/
tests/       export.test.mjs - contract for the published artifact
```

## License

MIT - see [LICENSE](LICENSE).
