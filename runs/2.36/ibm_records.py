# Comments taken out and folder names shortened for posting. The code is otherwise as we ran it.
None
import glob, os, re, gzip, json
B = os.path.expanduser('~/repo')
def _stamp(f):
    m = re.search(r'__(\d{8})T(\d{4})', f)
    if m: return m.group(1) + m.group(2)

    m = re.search(r'(\d{4})-(\d{2})-(\d{2})T(\d{2})-(\d{2})-(\d{2})([+-])(\d{2})-(\d{2})', f)
    if m:
        import datetime as _dt
        y, mo, d, hh, mi, ss, sg, oh, om = m.groups()
        off = _dt.timedelta(hours=int(oh), minutes=int(om)) * (1 if sg == '+' else -1)
        t = _dt.datetime(int(y), int(mo), int(d), int(hh), int(mi), int(ss)) - off
        return t.strftime('%Y%m%d%H%M')
    m = re.search(r'(\d{4})-(\d{2})-(\d{2})T(\d{2})-(\d{2})', f)
    if m and not re.search(r'T\d{2}-\d{2}-\d{2}Z', f):
        print('ibm_records WARNING: mirror file without UTC offset, read as UTC: %s' % os.path.basename(f), file=__import__('sys').stderr)
    return ''.join(m.groups()) if m else os.path.basename(f)
def files(chip, since=None, until=None):
    fs = glob.glob(f'{B}/yo/history/{chip}__*.json.gz') + glob.glob(f'{B}/qia_mirror/records/{chip}/*.json.gz')
    seen, out = set(), []
    for f in sorted(fs, key=_stamp):
        s = _stamp(f)
        if s in seen: continue
        if since and s < since: continue
        if until and s > until: continue
        seen.add(s); out.append(f)
    return out
def load(f):
    return json.load(gzip.open(f))
def stated_date(s):
    None
    import datetime as dt
    from zoneinfo import ZoneInfo
    s = str(s or '').strip()
    if not s: return None
    t = dt.datetime.fromisoformat(s.replace('Z', '+00:00').replace(' ', 'T'))
    if t.tzinfo is None: t = t.replace(tzinfo=ZoneInfo('America/New_York'))
    return t.astimezone(dt.timezone.utc)

def join_report(chip, fname, t, entries, prefix='zz_', unit='GHz', label=''):
    None
    import datetime as _dt
    st = None
    try:
        st = _dt.datetime.strptime(_stamp(fname)[:12], '%Y%m%d%H%M').replace(tzinfo=_dt.timezone.utc)
    except Exception:
        st = None
    vals = [x['value'] for x in entries if isinstance(x, dict) and str(x.get('name', '')).startswith(prefix) and x.get('unit') == unit]
    nz = sum(1 for v in vals if v == 0)
    age = None
    try:
        if st is not None and t is not None:
            age = round((t - st).total_seconds() / 86400, 2)
    except Exception:
        age = None
    warn = (age is not None and age > 3) or (len(vals) and nz / len(vals) >= 0.25) or not vals
    line = {'chip': chip, 'file': os.path.basename(str(fname)), 'age_days': age, 'entries': len(vals), 'zero_entries': nz, 'label': label, 'warn': bool(warn)}
    print('JOIN RECORD', json.dumps(line) + ('  <-- WARNING' if warn else ''))
    try:
        with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'ibm_join_log.jsonl'), 'a') as fh:
            fh.write(json.dumps(line) + '\n')
    except Exception:
        pass
    return line
