# Privacy and cookies

[Official site](https://acdac318.github.io/Aether/) · [Analytics settings under Visitors worldwide](https://acdac318.github.io/Aether/#visitors) · [日本語](#日本語)

Aether uses Google Analytics 4 (GA4) to count visitors to the public site and show which countries they visit from. Only aggregate totals, country counts and the time of the last report are shared through the public reporting endpoint. Country totals can overlap. The figures may miss visits or count the same person more than once.

## How measurement works

- Measurement starts automatically on the public landing page and guides. The GA4 tag receives the page view, browser and device information and request metadata, including the IP address used to estimate location. Aether sends the site root as the page address and leaves the referrer blank for this event. Advertising storage, ad personalization and Google signals are disabled in the tag configuration.
- In Japan and the United States the default allows analytics cookies to recognize repeat visits. The Google tag chooses its regional default. Elsewhere, including when the region is unknown, measurement starts with analytics storage disabled. Google may still receive measurement signals without analytics cookies. The site does not infer the region from the display language.
- The site sets a 90-day cookie lifetime and uses the `aether` prefix and the `/Aether/` path. Browser rules may shorten this lifetime. The analytics tag is excluded from the calculation workspace, local copies and desktop applications. Molecular inputs and calculation results are outside the analytics workflow.
- GitHub Pages serves the website. Google Apps Script returns the aggregate report even when you disable analytics. These services receive ordinary web requests. See [GitHub’s privacy statement](https://docs.github.com/en/site-policy/privacy-policies/github-general-privacy-statement) and [how Google uses data from sites that use its services](https://policies.google.com/technologies/partner-sites).

## Control your browser’s participation

Open **Visitors worldwide → Google Analytics settings** on the official site. Select **Stop analytics** to prevent future measurement and clear the site’s analytics cookies, or **Allow analytics cookies** to enable them. The site remembers an explicit choice in local storage under `aether.ga4.choice` until changed or cleared. If storage is unavailable the choice applies to the current page only. Earlier refusals are respected. Global Privacy Control and Do Not Track take priority over an opt-in. The site and workspace remain usable with analytics off.

For questions about the implementation, [contact the maintainer on GitHub](https://github.com/acdac318/Aether/issues). Please keep personal information out of public issues.

## 日本語

Aether公式サイトでは訪問者数と国・地域の分布を把握するため、Google Analytics 4 を利用しています。一般に公開する集計情報は訪問者の合計、国・地域ごとの人数、更新日時です。同じ人が複数の国から訪問した場合の重複や、記録されない訪問があるため、人数は概算です。

- 公式サイトのホームやガイドで自動計測します。Google にページ表示、端末・ブラウザー情報、地域の推定に使われるIPアドレスなどの通信情報が送られます。ページ表示イベントにはサイトのトップURLを指定し、参照元は空欄にします。広告用の保存、広告のパーソナライズ、Google シグナルはタグ設定で無効にしています。
- 日本と米国では再訪を区別するため、標準で解析用Cookieを使います。他の地域と地域不明の場合は、個別に許可するまで解析用Cookieを使わずに計測信号を送ります。地域はGoogleタグが判定し、画面の言語からは判断しません。
- Cookieの保存期間は90日、接頭辞は `aether`、パスは `/Aether/` です。ブラウザーにより期間が短くなる場合があります。作業画面、ローカル版、デスクトップ版に計測タグはありません。分子の入力や計算結果は集計対象外です。
- [公式サイトの訪問者欄](https://acdac318.github.io/Aether/?lang=ja#visitors)の「アクセス解析の設定」で「集計を停止」を選ぶと、以後の計測を停止し、解析用Cookieを削除します。「解析用Cookieを許可」も選べます。明示した選択は変更または消去するまでブラウザーのローカルストレージに記録します。保存できない場合はそのページ内だけ有効です。以前の拒否設定を引き継ぎ、ブラウザーの追跡拒否設定を優先します。
- 停止後もサイトと作業画面を使えます。サイト配信元のGitHub Pagesと公開集計値を返すGoogle Apps Scriptには通常の通信が発生します。[Googleのデータの利用](https://policies.google.com/technologies/partner-sites?hl=ja)と[GitHubのプライバシー声明](https://docs.github.com/ja/site-policy/privacy-policies/github-general-privacy-statement)をご確認ください。
