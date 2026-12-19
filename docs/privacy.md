# Privacy and cookies

[Official site](https://acdac318.github.io/Aether/) · [Analytics settings under Visitors worldwide](https://acdac318.github.io/Aether/#visitors)

Aether uses Google Analytics 4 (GA4) to count visitors to the public site and show which countries they visit from. Only aggregate totals, country counts and the time of the last report are shared through the public reporting endpoint. Country totals can overlap. The figures may miss visits or count the same person more than once.

## How measurement works

- Measurement starts automatically on the public landing page and guides. The GA4 tag receives the page view, browser and device information and request metadata, including the IP address used to estimate location. Aether sends the site root as the page address and leaves the referrer blank for this event. Advertising storage, ad personalization and Google signals are disabled in the tag configuration.
- In Japan and the United States the default allows analytics cookies to recognize repeat visits. The Google tag chooses its regional default. Elsewhere, including when the region is unknown, measurement starts with analytics storage disabled. Google may still receive measurement signals without analytics cookies. The site does not infer the region from the display language.
- The site sets a 90-day cookie lifetime and uses the `aether` prefix and the `/Aether/` path. Browser rules may shorten this lifetime. The analytics tag is excluded from the calculation workspace, local copies and desktop applications. Molecular inputs and calculation results are outside the analytics workflow.
- GitHub Pages serves the website. Google Apps Script returns the aggregate report even when you disable analytics. These services receive ordinary web requests. See [GitHub’s privacy statement](https://docs.github.com/en/site-policy/privacy-policies/github-general-privacy-statement) and [how Google uses data from sites that use its services](https://policies.google.com/technologies/partner-sites).

## Control your browser’s participation

Open **Visitors worldwide → Google Analytics settings** on the official site. Select **Stop analytics** to prevent future measurement and clear the site’s analytics cookies, or **Allow analytics cookies** to enable them. The site remembers an explicit choice in local storage under `aether.ga4.choice` until changed or cleared. If storage is unavailable the choice applies to the current page only. Earlier refusals are respected. Global Privacy Control and Do Not Track take priority over an opt-in. The site and workspace remain usable with analytics off.

For questions about the implementation, [contact the maintainer on GitHub](https://github.com/acdac318/Aether/issues). Please keep personal information out of public issues.
