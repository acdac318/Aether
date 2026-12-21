# Privacy and cookies

[Official site](https://acdac318.github.io/Aether/)

## Page views

Aether counts each load of its public Home and guide shell, including repeat visits and reloads. Switching languages or moving within the same document does not add a view. This measures page loads, not distinct people. The counter has no scheduled reset.

Home shows the cumulative page view total and country or region counts since December 20, 2026. Anyone can read those aggregates. The management dashboard remains private. The calculation workspace, embedded copies and desktop software are excluded. Molecular inputs and calculation results are never sent to the counter.

## Country estimates

The browser requests a two-letter country code from [GeoJS](https://www.geojs.io/docs/v1/endpoints/country/). GeoJS and its network provider see the connection IP address and ordinary request headers. The request omits credentials and the referring page. See the [GeoJS privacy policy](https://www.geojs.io/privacy/).

Aether sends a fixed message with that country code to a Google Apps Script web app. If the lookup fails or takes too long, the message contains an unknown code. The script stores only the cumulative total, start time and aggregate country counts. It does not store IP addresses, device IDs or individual visit records. The dashboard includes earlier views without a country in “Other”. VPNs, blocked requests, service limits and automated traffic can affect these statistics.

The current counter uses no analytics cookies or browser identifiers. It replaces the Google Analytics tag. GitHub Pages hosts the site and Google hosts the web app. These providers process ordinary connection information. See [GitHub's privacy statement](https://docs.github.com/en/site-policy/privacy-policies/github-general-privacy-statement) and [Google's privacy policy](https://policies.google.com/privacy).

For a faster first view, the page can include a copy of the public totals. The browser may also reuse the same public counts for up to 24 hours while waiting for a refresh. This copy contains the public report address, a whole-hour timestamp, totals and country counts. It contains no visitor identifier or individual country lookup. The local copy is skipped for Global Privacy Control, Do Not Track and saved opt-outs.

## Your choices

With Global Privacy Control enabled, Home skips GeoJS. It sends a single fixed “unknown country” message to the counter with no cookie, identifier, page URL or referrer. This increments the “Other” aggregate. Like any web request, Google receives the connection IP and ordinary request headers. No data is used for advertising or sold.

To exclude a page load entirely from counting, enable Do Not Track. Aether also honors earlier opt-outs saved on the device under `aether.ga4.choice`. These choices take priority over the aggregate mode. The page can still request the public totals without adding a view. A blocked counter request is not retried through another channel.

[Contact the maintainer on GitHub](https://github.com/acdac318/Aether/issues). Please keep personal information out of public issues.
