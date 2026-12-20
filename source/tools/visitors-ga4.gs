// Public web app only. No dashboard handlers and no per-visitor storage.
function reply_(status, data) {
  // Publish only the cumulative counters. Never serialize the stored object.
  const result = {status};
  if (status === 'ok' && data) {
    const total = data.total;
    if (!Number.isSafeInteger(total) || total < 0) return reply_('unavailable');
    const countries = [];
    let remaining = total;
    for (const [country,count] of Object.entries(data.countries || {})) {
      if (!/^[A-Z]{2}$/.test(country) || country === 'XX' ||
          !Number.isSafeInteger(count) || count < 0 || count > remaining) return reply_('unavailable');
      if (count) countries.push({country,count});
      remaining -= count;
    }
    result.total = total;
    result.countries = countries.sort((a,b)=>b.count-a.count || a.country.localeCompare(b.country));
  }
  return ContentService.createTextOutput(JSON.stringify(result)).setMimeType(ContentService.MimeType.JSON);
}
function doGet(e) {
  if (!e || !e.parameter || e.parameter.report !== 'public') return reply_('private');
  try {
    const raw = PropertiesService.getScriptProperties().getProperty('aether-site-views-v1');
    return raw ? reply_('ok', JSON.parse(raw)) : reply_('unavailable');
  } catch (err) {
    return reply_('unavailable');
  }
}
function doPost(e) {
  const body = e && e.postData && e.postData.contents;
  const match = typeof body === 'string' && /^aether-public-page-v2:([A-Z]{2})$/.exec(body);
  // Older cached copies send v1, with no country.
  if (!match && body !== 'aether-public-page-v1') return reply_('invalid');
  const country = match ? match[1] : 'XX';
  const codes = ' AD AE AF AG AI AL AM AO AQ AR AS AT AU AW AX AZ BA BB BD BE BF BG BH BI BJ BL BM BN BO BQ BR BS BT BV BW BY BZ CA CC CD CF CG CH CI CK CL CM CN CO CR CU CV CW CX CY CZ DE DJ DK DM DO DZ EC EE EG EH ER ES ET FI FJ FK FM FO FR GA GB GD GE GF GG GH GI GL GM GN GP GQ GR GS GT GU GW GY HK HM HN HR HT HU ID IE IL IM IN IO IQ IR IS IT JE JM JO JP KE KG KH KI KM KN KP KR KW KY KZ LA LB LC LI LK LR LS LT LU LV LY MA MC MD ME MF MG MH MK ML MM MN MO MP MQ MR MS MT MU MV MW MX MY MZ NA NC NE NF NG NI NL NO NP NR NU NZ OM PA PE PF PG PH PK PL PM PN PR PS PT PW PY QA RE RO RS RU RW SA SB SC SD SE SG SH SI SJ SK SL SM SN SO SR SS ST SV SX SY SZ TC TD TF TG TH TJ TK TL TM TN TO TR TT TV TW TZ UA UG UM US UY UZ VA VC VE VG VI VN VU WF WS XK YE YT ZA ZM ZW ';
  const lock = LockService.getScriptLock();
  if (!lock.tryLock(6000)) return reply_('busy');
  try {
    const store = PropertiesService.getScriptProperties();
    const key = 'aether-site-views-v1';
    const raw = store.getProperty(key);
    const data = raw === null ? {total:0, started:null} : JSON.parse(raw);
    if (!Number.isSafeInteger(data.total) || data.total < 0 || data.total >= Number.MAX_SAFE_INTEGER) throw Error();
    if (!data.started) data.started = new Date().toISOString();
    if (codes.includes(' '+country+' ')) {
      if (!data.countries) data.countries = {};
      const count = data.countries[country] || 0;
      if (!Number.isSafeInteger(count) || count < 0 || count > data.total) throw Error();
      data.countries[country] = count + 1;
    }
    data.total++;
    store.setProperty(key, JSON.stringify(data));
    return reply_('ok', match ? data : null);
  } catch (err) {
    return reply_('unavailable');
  } finally {
    lock.releaseLock();
  }
}
