# Deploying Triascade

Triascade can be distributed in two ways. The static bundle requires neither an R installation nor
a server account, because it runs entirely in the browser.

## Option 1: static bundle

The app can be compiled with [shinylive](https://posit-dev.github.io/shinylive/) into a
self-contained static website (a folder of HTML, JavaScript and WebAssembly files). It runs R in the
browser through webR, so users need only a current browser (Chrome, Edge, Firefox or Safari). The
first load downloads about 30-60 MB of R packages and takes 20-40 s. Later loads use the browser
cache.

The compiled site is a folder named `ici_shinylive_site/` (also distributed as
`ici_shinylive_site.zip`). It is not stored in this repository.

The folder can be served from any static host:

- **Netlify Drop:** drag the `ici_shinylive_site` folder onto <https://app.netlify.com/drop>.
  This returns a public URL without an account. The site is temporary unless it is claimed with an
  account.
- **GitHub Pages:** copy the folder into a repository's `docs/` folder (or a `gh-pages` branch),
  enable Pages, and use the Pages URL.
- **Any web server or S3 bucket:** upload the folder and serve `index.html`.

To preview the site locally:

```bash
cd ici_shinylive_site
python3 -m http.server 8000
# open http://localhost:8000
```

The site must be served over http(s). Opening `index.html` directly from disk (`file://`) does not
work.

## Option 2: shinyapps.io

A hosted deployment on [shinyapps.io](https://www.shinyapps.io) gives a persistent link and
requires a free account.

1. Create an account and obtain a token (Account -> Tokens).
2. In R, from the repository root:

   ```r
   install.packages("rsconnect")
   rsconnect::setAccountInfo(name="<account>", token="<token>", secret="<secret>")
   rsconnect::deployApp("app", appFiles = c(
     "app.R", "ici_locked_reference.R", "score_cohort.R",
     "references/ICI_v2_singscore.rds", "example_cohort.csv", "www/icon.svg"))
   ```

The app then runs on an R server with the same behavior as a local installation.

## Functions available in a deployed copy

- **Patient report:** select a patient or upload a one-sample file, then read the archetype call,
  the standardized-score gauge for the three layers and the cascade drill-down.
- **Cohort explorer:** upload a cohort (CSV, TSV or Excel, gene x sample) or use the bundled
  example. The explorer shows archetype proportions, layer distributions, the per-patient beeswarm
  and the results table, and exports a cohort PDF.
- **Load example cohort** loads the bundled example without an input file.

**Research use only.** The app is investigational. It ships only public example data (an
IMvigor210 subset) and contains no patient data.
