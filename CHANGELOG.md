# CHANGELOG

<!-- version list -->

## v1.8.1 (2026-12-11)

### Bug Fixes

- Propagate photometry errors using both input and output units
  ([`44e7183`](https://github.com/astro-otter/otter/commit/44e7183d3eb046558010281e06bbe449002a3e2c))

### Testing

- Cover clean_photometry error propagation for mag/flux in and out
  ([`44e7183`](https://github.com/astro-otter/otter/commit/44e7183d3eb046558010281e06bbe449002a3e2c))


## v1.8.0 (2026-12-11)

### Features

- Add 1D spectra support (schema, file reader, merge, plotting)
  ([#75](https://github.com/astro-otter/otter/pull/75),
  [`5ca94a8`](https://github.com/astro-otter/otter/commit/5ca94a8b9c9c907a8b41f35c217dc3994e4b6e9d))


## v1.7.0 (2026-12-11)

### Bug Fixes

- Added host extinction functionality
  ([`9e30ab1`](https://github.com/astro-otter/otter/commit/9e30ab1977ec87740f9854b5b06e0ea5c35db934))

- Changing np.trapezoid to np.trapz in testing
  ([`9e30ab1`](https://github.com/astro-otter/otter/commit/9e30ab1977ec87740f9854b5b06e0ea5c35db934))

### Features

- Blackbody fitting optical+UV SEDs
  ([`9e30ab1`](https://github.com/astro-otter/otter/commit/9e30ab1977ec87740f9854b5b06e0ea5c35db934))


## v1.6.1 (2026-12-11)

### Bug Fixes

- Clean_photometry dropping X-ray counts when astropy.cosmology is imported
  ([#77](https://github.com/astro-otter/otter/pull/77),
  [`5d45024`](https://github.com/astro-otter/otter/commit/5d450242b87a9f2cccc87a03f32b87d85b649771))


## v1.6.0 (2026-12-09)

### Bug Fixes

- Add restriction to numpy version for older python versions
  ([#73](https://github.com/astro-otter/otter/pull/73),
  [`6ccdbad`](https://github.com/astro-otter/otter/commit/6ccdbad295a44afc96bd957c51763c1fbb05e390))

- Don't count dataset-level provenance as photometry rows
  ([#73](https://github.com/astro-otter/otter/pull/73),
  [`6ccdbad`](https://github.com/astro-otter/otter/commit/6ccdbad295a44afc96bd957c51763c1fbb05e390))

- Don't remove merge subkeys while iterating over them
  ([#73](https://github.com/astro-otter/otter/pull/73),
  [`6ccdbad`](https://github.com/astro-otter/otter/commit/6ccdbad295a44afc96bd957c51763c1fbb05e390))

- Improved logging when merging with local datasets
  ([#73](https://github.com/astro-otter/otter/pull/73),
  [`6ccdbad`](https://github.com/astro-otter/otter/commit/6ccdbad295a44afc96bd957c51763c1fbb05e390))

- Make the ads bibcode search more robust to e.g., arxiv identifiers
  ([#73](https://github.com/astro-otter/otter/pull/73),
  [`6ccdbad`](https://github.com/astro-otter/otter/commit/6ccdbad295a44afc96bd957c51763c1fbb05e390))

- Merge photometry row-by-row for matching reference/obs_type/telescope
  ([#73](https://github.com/astro-otter/otter/pull/73),
  [`6ccdbad`](https://github.com/astro-otter/otter/commit/6ccdbad295a44afc96bd957c51763c1fbb05e390))

- Protect from a missing corr_av column ([#73](https://github.com/astro-otter/otter/pull/73),
  [`6ccdbad`](https://github.com/astro-otter/otter/commit/6ccdbad295a44afc96bd957c51763c1fbb05e390))

- Return the model from PhotometrySchema and OtterSchema validators
  ([#73](https://github.com/astro-otter/otter/pull/73),
  [`6ccdbad`](https://github.com/astro-otter/otter/commit/6ccdbad295a44afc96bd957c51763c1fbb05e390))

- Send the declination, not the RA, to the ATLAS forced photometry API
  ([#73](https://github.com/astro-otter/otter/pull/73),
  [`6ccdbad`](https://github.com/astro-otter/otter/commit/6ccdbad295a44afc96bd957c51763c1fbb05e390))

- Skip dustmaps when OSError ([#73](https://github.com/astro-otter/otter/pull/73),
  [`6ccdbad`](https://github.com/astro-otter/otter/commit/6ccdbad295a44afc96bd957c51763c1fbb05e390))

- Soften pandas dependency issue ([#73](https://github.com/astro-otter/otter/pull/73),
  [`6ccdbad`](https://github.com/astro-otter/otter/commit/6ccdbad295a44afc96bd957c51763c1fbb05e390))

- Some bugs in from_csvs ([#73](https://github.com/astro-otter/otter/pull/73),
  [`6ccdbad`](https://github.com/astro-otter/otter/commit/6ccdbad295a44afc96bd957c51763c1fbb05e390))

- Update documentation and API examples ([#73](https://github.com/astro-otter/otter/pull/73),
  [`6ccdbad`](https://github.com/astro-otter/otter/commit/6ccdbad295a44afc96bd957c51763c1fbb05e390))

- Workflow file for automated testing ([#73](https://github.com/astro-otter/otter/pull/73),
  [`6ccdbad`](https://github.com/astro-otter/otter/commit/6ccdbad295a44afc96bd957c51763c1fbb05e390))

### Documentation

- Describe the provenance field ([#73](https://github.com/astro-otter/otter/pull/73),
  [`6ccdbad`](https://github.com/astro-otter/otter/commit/6ccdbad295a44afc96bd957c51763c1fbb05e390))

### Features

- Add optional per-entry provenance to the schema
  ([#73](https://github.com/astro-otter/otter/pull/73),
  [`6ccdbad`](https://github.com/astro-otter/otter/commit/6ccdbad295a44afc96bd957c51763c1fbb05e390))

- Read corr_* flags and provenance in from_csvs
  ([#73](https://github.com/astro-otter/otter/pull/73),
  [`6ccdbad`](https://github.com/astro-otter/otter/commit/6ccdbad295a44afc96bd957c51763c1fbb05e390))


## v1.5.2 (2026-11-15)

### Bug Fixes

- Add restriction to numpy version for older python versions
  ([#71](https://github.com/astro-otter/otter/pull/71),
  [`0fa3246`](https://github.com/astro-otter/otter/commit/0fa32469ba0711a441605334794c10c0485d59c8))

- Improved logging when merging with local datasets
  ([#71](https://github.com/astro-otter/otter/pull/71),
  [`0fa3246`](https://github.com/astro-otter/otter/commit/0fa32469ba0711a441605334794c10c0485d59c8))

- Make the ads bibcode search more robust to e.g., arxiv identifiers
  ([#71](https://github.com/astro-otter/otter/pull/71),
  [`0fa3246`](https://github.com/astro-otter/otter/commit/0fa32469ba0711a441605334794c10c0485d59c8))

- Protect from a missing corr_av column ([#71](https://github.com/astro-otter/otter/pull/71),
  [`0fa3246`](https://github.com/astro-otter/otter/commit/0fa32469ba0711a441605334794c10c0485d59c8))

- Send the declination, not the RA, to the ATLAS forced photometry API
  ([#71](https://github.com/astro-otter/otter/pull/71),
  [`0fa3246`](https://github.com/astro-otter/otter/commit/0fa32469ba0711a441605334794c10c0485d59c8))

- Skip dustmaps when OSError ([#71](https://github.com/astro-otter/otter/pull/71),
  [`0fa3246`](https://github.com/astro-otter/otter/commit/0fa32469ba0711a441605334794c10c0485d59c8))

- Soften pandas dependency issue ([#71](https://github.com/astro-otter/otter/pull/71),
  [`0fa3246`](https://github.com/astro-otter/otter/commit/0fa32469ba0711a441605334794c10c0485d59c8))

- Some bugs in from_csvs ([#71](https://github.com/astro-otter/otter/pull/71),
  [`0fa3246`](https://github.com/astro-otter/otter/commit/0fa32469ba0711a441605334794c10c0485d59c8))

- Update documentation and API examples ([#71](https://github.com/astro-otter/otter/pull/71),
  [`0fa3246`](https://github.com/astro-otter/otter/commit/0fa32469ba0711a441605334794c10c0485d59c8))

- Workflow file for automated testing ([#71](https://github.com/astro-otter/otter/pull/71),
  [`0fa3246`](https://github.com/astro-otter/otter/commit/0fa32469ba0711a441605334794c10c0485d59c8))


## v1.5.1 (2026-11-05)

### Bug Fixes

- Add restriction to numpy version for older python versions
  ([#70](https://github.com/astro-otter/otter/pull/70),
  [`ff3c875`](https://github.com/astro-otter/otter/commit/ff3c875700d0b292918cf3af076e7c07c65d1410))

- Improved logging when merging with local datasets
  ([#70](https://github.com/astro-otter/otter/pull/70),
  [`ff3c875`](https://github.com/astro-otter/otter/commit/ff3c875700d0b292918cf3af076e7c07c65d1410))

- Make the ads bibcode search more robust to e.g., arxiv identifiers
  ([#70](https://github.com/astro-otter/otter/pull/70),
  [`ff3c875`](https://github.com/astro-otter/otter/commit/ff3c875700d0b292918cf3af076e7c07c65d1410))

- Protect from a missing corr_av column ([#70](https://github.com/astro-otter/otter/pull/70),
  [`ff3c875`](https://github.com/astro-otter/otter/commit/ff3c875700d0b292918cf3af076e7c07c65d1410))

- Send the declination, not the RA, to the ATLAS forced photometry API
  ([#70](https://github.com/astro-otter/otter/pull/70),
  [`ff3c875`](https://github.com/astro-otter/otter/commit/ff3c875700d0b292918cf3af076e7c07c65d1410))

- Soften pandas dependency issue ([#70](https://github.com/astro-otter/otter/pull/70),
  [`ff3c875`](https://github.com/astro-otter/otter/commit/ff3c875700d0b292918cf3af076e7c07c65d1410))

- Some bugs in from_csvs ([#70](https://github.com/astro-otter/otter/pull/70),
  [`ff3c875`](https://github.com/astro-otter/otter/commit/ff3c875700d0b292918cf3af076e7c07c65d1410))

- Update documentation and API examples ([#70](https://github.com/astro-otter/otter/pull/70),
  [`ff3c875`](https://github.com/astro-otter/otter/commit/ff3c875700d0b292918cf3af076e7c07c65d1410))

- Workflow file for automated testing ([#70](https://github.com/astro-otter/otter/pull/70),
  [`ff3c875`](https://github.com/astro-otter/otter/commit/ff3c875700d0b292918cf3af076e7c07c65d1410))


## v1.5.0 (2026-09-06)

### Bug Fixes

- Issue with mw ext correction in magnitude space
  ([#68](https://github.com/astro-otter/otter/pull/68),
  [`ae81f54`](https://github.com/astro-otter/otter/commit/ae81f542b3e82dc7a3ef5e059810671ca6106d5e))

- Make sure we aren't double MW extinction correctinggit add .
  ([#68](https://github.com/astro-otter/otter/pull/68),
  [`ae81f54`](https://github.com/astro-otter/otter/commit/ae81f542b3e82dc7a3ef5e059810671ca6106d5e))

- Query_blast host queries to align with their new api output
  ([#68](https://github.com/astro-otter/otter/pull/68),
  [`ae81f54`](https://github.com/astro-otter/otter/commit/ae81f542b3e82dc7a3ef5e059810671ca6106d5e))

- Stop tracking various testing artifacts ([#68](https://github.com/astro-otter/otter/pull/68),
  [`ae81f54`](https://github.com/astro-otter/otter/commit/ae81f542b3e82dc7a3ef5e059810671ca6106d5e))

- Try to fix issue with dustmaps fetch headers not be properly parsed when sent to dataverse
  ([#68](https://github.com/astro-otter/otter/pull/68),
  [`ae81f54`](https://github.com/astro-otter/otter/commit/ae81f542b3e82dc7a3ef5e059810671ca6106d5e))

### Features

- Handle the ignore flag in the photometry parsing
  ([#68](https://github.com/astro-otter/otter/pull/68),
  [`ae81f54`](https://github.com/astro-otter/otter/commit/ae81f542b3e82dc7a3ef5e059810671ca6106d5e))


## v1.4.0 (2026-08-07)

### Bug Fixes

- Stop tracking various testing artifacts ([#67](https://github.com/astro-otter/otter/pull/67),
  [`fa3ba72`](https://github.com/astro-otter/otter/commit/fa3ba729ff0c380e1f49191ce1f47588449da3af))

### Features

- Handle the ignore flag in the photometry parsing
  ([#67](https://github.com/astro-otter/otter/pull/67),
  [`fa3ba72`](https://github.com/astro-otter/otter/commit/fa3ba729ff0c380e1f49191ce1f47588449da3af))


## v1.3.0 (2026-07-31)

### Features

- Lazy import dustmaps to enable it as an optional requirement
  ([`0a5d19c`](https://github.com/astro-otter/otter/commit/0a5d19c89dadf4e0abeaf1354b4b39b6c8f3bb0e))


## v1.2.6 (2026-07-16)

### Bug Fixes

- Add restriction to numpy version for older python versions
  ([`b820853`](https://github.com/astro-otter/otter/commit/b820853e5aac4deba494ae28947e2ec71bcc692d))

- Soften pandas dependency issue
  ([`ba2e803`](https://github.com/astro-otter/otter/commit/ba2e8037b584b89c3371fa7c272d6e616a939013))

- Some bugs in from_csvs
  ([`4665d44`](https://github.com/astro-otter/otter/commit/4665d4469a960d560854acd3c987b1f39d0186a1))

- Update documentation and API examples
  ([`66df49e`](https://github.com/astro-otter/otter/commit/66df49e51de04f937fca223aa3a3a137c005cff4))

- Workflow file for automated testing
  ([`35a3a66`](https://github.com/astro-otter/otter/commit/35a3a663c54189a83681e12a5f2ae4e9e430917e))


## v1.2.5 (2026-04-28)

### Bug Fixes

- Improved logging when merging with local datasets
  ([`a51e1fc`](https://github.com/astro-otter/otter/commit/a51e1fca67c0a6818488d626391bab01cdacbd32))

- Make the ads bibcode search more robust to e.g., arxiv identifiers
  ([`cd0ae26`](https://github.com/astro-otter/otter/commit/cd0ae26e4ee40f887f32f44623830d4cc2f06e5e))


## v1.2.3 (2026-04-05)

### Bug Fixes

- Cone search bug highlighted in issue #45
  ([`bc0cbe6`](https://github.com/astro-otter/otter/commit/bc0cbe69d24b211056908c07856555ce7c3b65ec))

- REST API cone search example
  ([`7289008`](https://github.com/astro-otter/otter/commit/7289008a4b1ec96c353f731eb5d94273bae59c65))

- Update rest api docs
  ([`35f3ad8`](https://github.com/astro-otter/otter/commit/35f3ad898eb64ef68e816563cd73b9377eb5edce))


## v1.2.2 (2026-04-01)

### Bug Fixes

- Missed versioning update from PR 49
  ([`6cd404d`](https://github.com/astro-otter/otter/commit/6cd404de464ccc3e2e66714ad4acc2723c70e0be))


## v1.2.1 (2026-03-19)

### Bug Fixes

- Minimal installation to not use non-existent dependencies
  ([`aa15a0b`](https://github.com/astro-otter/otter/commit/aa15a0b7e177bb0c131f19f463ae9ff4624946d7))


## v1.2.0 (2026-03-18)

### Bug Fixes

- Add more info to the API docs. partially Addresses Issue #45
  ([`008f2f2`](https://github.com/astro-otter/otter/commit/008f2f2860b753bec0f5c1a52512441c4d6133a5))

- Make installation more minimal, with additional optional dependencies (see Issue #45)
  ([`46720a6`](https://github.com/astro-otter/otter/commit/46720a636ba39022fba525ca2a4af1f5dfcbe234))

- Uapdate Otter.upload to add the new _ra and _dec keys that are needed for fast cone searching
  ([`436f728`](https://github.com/astro-otter/otter/commit/436f728d7dc421b049f6398b96626844c0f283df))

### Features

- Handle queries that return larger datasets using the batch size argument
  ([`0a8d455`](https://github.com/astro-otter/otter/commit/0a8d4553025e8253e061c7b3990e832e3ab0eed3))


## v1.1.1 (2026-02-19)

### Bug Fixes

- Upperlimit flagging issue
  ([`c91a709`](https://github.com/astro-otter/otter/commit/c91a709a780586ec157ae5470a164b92e90a1b5b))


## v1.1.0 (2026-01-27)

### Bug Fixes

- A NaN bug in _merge_arbitrary
  ([`b74436e`](https://github.com/astro-otter/otter/commit/b74436e00c1274524e89a69344a98025c312d20b))

- Edit pandas version requirement for wiserep_api
  ([`52ad10f`](https://github.com/astro-otter/otter/commit/52ad10f7364176548222bc56fe2695152de5d17d))

- Minor issue with pytest decorator
  ([`1b1dbe2`](https://github.com/astro-otter/otter/commit/1b1dbe23f56e66b04f452364ed6c2a39b840d2d8))

- Raising the query wiserep exception to keep track of the full traceback
  ([`4259496`](https://github.com/astro-otter/otter/commit/4259496e04b625d5f58c3b1746bc3e0988941b6e))

### Features

- Acatch an re-raise a better error if the object is not on wiserep
  ([`2036c21`](https://github.com/astro-otter/otter/commit/2036c2119f6c9cd0c5a3c0e942c09deb1518112c))


## v1.0.2 (2026-01-19)

### Bug Fixes

- Catch and handle documents that don't have the telescope column when cleaning the phot
  ([`11a9475`](https://github.com/astro-otter/otter/commit/11a947532df5e251f4b96ae4727790a9ccdb4bde))


## v1.0.1 (2026-01-19)

### Bug Fixes

- A bug in the photometry deduplication code
  ([`0227fb0`](https://github.com/astro-otter/otter/commit/0227fb060b8b9a99292505ef5d4becc3669dfa9d))

- Add argument to clean photometry that allows users to drop not host subtracted data
  ([`ea1fe31`](https://github.com/astro-otter/otter/commit/ea1fe314f00284516f05d42f7f5b7ea6b0aaea38))

- Allow users to pass additional kwargs to Transient.clean_photometry from Otter.get_phot
  ([`3ef876c`](https://github.com/astro-otter/otter/commit/3ef876cd8caab95716fda37ada0e647b24c0e0c6))

- Bug in filter name cleanup
  ([`6066926`](https://github.com/astro-otter/otter/commit/606692606090c3577d9046ba616caea697552580))

- Ensure the date_min/date_max cols are in the photometry df before filtering on them
  ([`dfc7229`](https://github.com/astro-otter/otter/commit/dfc7229b7ff7fea2756b55b4c4108f3f41b2690d))

- This is a patch for when date_min and date_max are null rather than NaN
  ([`83ec951`](https://github.com/astro-otter/otter/commit/83ec95134be32049158bc228b2e87366543d523d))


## v0.7.0 (2025-12-16)

### Bug Fixes

- Allow users to pass numpy arrays of names to Otter.query/Otter.get_meta (Issue #19)
  ([`ce89ccc`](https://github.com/astro-otter/otter/commit/ce89ccc3e13e6a9eb720199720b1998dfbd12b99))

- Fully address issue #32
  ([`63b7d0d`](https://github.com/astro-otter/otter/commit/63b7d0d2cf359b08040d59a879f021c2f2ba6421))

- Minor bug in photometry de-reddening
  ([`c6e5e33`](https://github.com/astro-otter/otter/commit/c6e5e33aa4718d158d32b9adf7a7320319bec0ec))

- Modernize test_transient unit tests
  ([`81e87e2`](https://github.com/astro-otter/otter/commit/81e87e25b1440f9d2e76f73516c71a6cad81b503))

- Plotter to use the prod db rather than dev
  ([`03351ce`](https://github.com/astro-otter/otter/commit/03351cec09ee8d09e71968d3fa30ef681a28052d))

- Redshift is now cast as a float (Issue #20)
  ([`7fba7a6`](https://github.com/astro-otter/otter/commit/7fba7a695e43d4fcf062cd914e385f94a0211e62))

### Features

- Add automatic MW dust extinction correction to Transient.clean_photometry
  ([`341fd2c`](https://github.com/astro-otter/otter/commit/341fd2c28e4b00d70b280d564a03f1aa7d2954d6))

- Standardize UVOIR filter names (Issue #21)
  ([`d798bbd`](https://github.com/astro-otter/otter/commit/d798bbde316316018cc6dbeade86f0dfe349cf0d))


## v0.6.2 (2025-12-12)

### Bug Fixes

- Add specific paths to only run CI unit tests when those files are edited
  ([`3b263ab`](https://github.com/astro-otter/otter/commit/3b263abe9167998614a84d8347a14b09c0aec32e))


## v0.6.1 (2025-12-12)

### Bug Fixes

- Ensure we don't run the semver workflow in an infinite loop
  ([`ec32d65`](https://github.com/astro-otter/otter/commit/ec32d6563ad5def4204892a92f5e3ac1a53d0f6b))


## v0.6.0 (2025-12-12)

### Bug Fixes

- A typo in the semver workflow
  ([`4666eaa`](https://github.com/astro-otter/otter/commit/4666eaa86fa4c9524daa0954c9f5df58301e0ad7))

- Add new semver.yml
  ([`cafbe26`](https://github.com/astro-otter/otter/commit/cafbe2648181ab067b4ed2976fd3931370d36033))

- Allow for versions to start with 0 with semantic-versioning
  ([`00bb113`](https://github.com/astro-otter/otter/commit/00bb113133bf358202b83e3e9f6ef04ee8bf5418))

- Following python-semantic-version docs add the token argument to actions/checkout
  ([`3a02c1f`](https://github.com/astro-otter/otter/commit/3a02c1f36e587f5134f827f4788a9e0b09815c68))

- Try adding in the repository name explicitly
  ([`43deea5`](https://github.com/astro-otter/otter/commit/43deea50cab952d2387c21f6b013a52059219c20))

- Try again with the semver workflow
  ([`6b7f948`](https://github.com/astro-otter/otter/commit/6b7f94866eb58a80f2fd17a6db5d3de6893beeb8))

- Try again with the semver workflow
  ([`c51e999`](https://github.com/astro-otter/otter/commit/c51e99971d768524b5d7786e05c1ecfec2c2c9f8))

- Try to fix the semver workflow file
  ([`9bb8bce`](https://github.com/astro-otter/otter/commit/9bb8bce1c642529f4c4658a14f1281d466b24dee))

- Try using a PAT instead of GITHUB_TOKEN
  ([`85deeff`](https://github.com/astro-otter/otter/commit/85deeffcd5fe638c865eab45cdc3f034cc1d177e))

- Update to use more recent versions of github actions
  ([`84926d8`](https://github.com/astro-otter/otter/commit/84926d87c5822b9a1163fb4fcb4fb58e06067b94))

### Features

- Try to add semantic versioning automatically
  ([`33f7664`](https://github.com/astro-otter/otter/commit/33f7664930b3742753fb67ad1906085f38515653))
