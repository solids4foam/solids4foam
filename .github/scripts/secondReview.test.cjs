const {test} = require('node:test');
const assert = require('node:assert/strict');
const fs = require('node:fs');
const os = require('node:os');
const path = require('node:path');
const {collect, changed, formatSecond, runFable, disputeChange, parseArgs, marker, fable} =
  require('./secondReview.cjs');
const {buildPrompt, inputFile} = require('./claudeReview.cjs');

const pr = {number: 7, state: 'open', draft: false, head: {sha: 'c'.repeat(40)},
  base: {ref: 'development', sha: 'd'.repeat(40)}, title: 'T', body: 'B'};
const files = [{filename: 'src/solids4FoamModels/numerics/x.C', status: 'modified',
  patch: '@@ -1 +1 @@\n-a\n+b'}];
function fakeApi(prData = pr, contents = {}) {
  const raws = [], fetched = [];
  return {raws, fetched,
    file: endpoint => {
      fetched.push(endpoint);
      const name = decodeURIComponent(endpoint.replace(/^repos\/[^/]+\/[^/]+\/contents\//, '')
        .replace(/\?.*$/, ''));
      if (!(name in contents)) throw new Error('gh: Not Found (HTTP 404)');
      const bytes = Buffer.from(contents[name]);
      return {type: 'file', encoding: 'base64', size: bytes.length, content: bytes.toString('base64')};
    },
    json: () => prData,
    list: () => files,
    raw: endpoint => {
      raws.push(endpoint);
      if (endpoint.includes('CHANGELOG.md')) return '## [v9.9] - date\n';
      if (endpoint.includes('SKILL.md')) return '---\nname: s\n---\n\nBASE SKILL\n';
      return 'BASE INSTRUCTIONS';
    }};
}

test('second review builds the CI prompt from the base branch on GitHub, not the local tree', async () => {
  const api = fakeApi();
  const c = await collect(7, api);
  assert.ok(api.raws.length === 3 && api.raws.every(e => e.endsWith('?ref=development')));
  assert.match(c.prompt, /^BASE INSTRUCTIONS\n\n## Repository guide/);
  assert.match(c.prompt, /Latest released version in CHANGELOG.md: v9\.9/);
  assert.match(c.prompt, /BASE SKILL/);
  assert.equal(c.prompt, buildPrompt(pr, files, endpoint => api.raw(`x/${endpoint}?ref=development`)).prompt);
  assert.equal(c.floor, 'LOW');
  assert.deepEqual(c.triggered, []);
  assert.ok(!c.prompt.includes('Claude advisory review'));
});

test('second review adds full files from the PR head SHA, with encoded paths', async () => {
  const api = fakeApi(pr, {'src/solids4FoamModels/numerics/x.C': 'int whole() { return 1; }\n'});
  const c = await collect(7, api);
  // The unchanged matching header is tried too; here it does not exist.
  assert.deepEqual(api.fetched, ['x.C', 'x.H'].map(name =>
    `repos/solids4foam/solids4foam/contents/src/solids4FoamModels/numerics/${name}?ref=${pr.head.sha}`));
  assert.ok(api.raws.length === 3);
  assert.deepEqual(c.coverage.full_files, ['src/solids4FoamModels/numerics/x.C']);
  assert.ok(JSON.parse(c.data.split('UNTRUSTED PR DATA (JSON):\n')[1]).full_files[0].content
    .includes('int whole()'));
  // An untrusted path cannot add query parameters or leave the contents endpoint.
  const odd = fakeApi();
  files.push({filename: 'src/a b/x?ref=main#y.C', status: 'modified', patch: '@@ -1 +1 @@\n-a\n+b'});
  try {
    await collect(7, odd);
  } finally {
    files.pop();
  }
  assert.ok(odd.fetched.some(e => e.includes('src/a%20b/x%3Fref%3Dmain%23y.C?ref=')));
});

test('second review refuses PRs that are closed, drafts or not into development', async () => {
  await assert.rejects(collect(7, fakeApi({...pr, state: 'closed'})), /not open/);
  await assert.rejects(collect(7, fakeApi({...pr, draft: true})), /not open/);
  await assert.rejects(collect(7, fakeApi({...pr, base: {ref: 'master', sha: pr.base.sha}})), /not open/);
  await assert.rejects(collect(7, fakeApi({...pr, base: {ref: 'feature-x'}})), /not open/);
});

test('second review is not posted if the PR changed in any way CI also checks', async () => {
  assert.equal(changed(pr, structuredClone(pr)), false);
  for (const now of [{...pr, state: 'closed'}, {...pr, draft: true},
    {...pr, head: {sha: 'e'.repeat(40)}}, {...pr, base: {...pr.base, ref: 'master'}},
    {...pr, base: {...pr.base, sha: 'f'.repeat(40)}}]) {
    assert.equal(changed(pr, now), true);
  }
  // During collection too: a retarget between the two reads aborts.
  let reads = 0;
  const api = {...fakeApi(), json: () => (reads++ ? {...pr, base: {...pr.base, ref: 'master'}} : pr)};
  await assert.rejects(collect(7, api), /changed during collection/);
});

// A report whose components give LOW.
const lowReport = (extra = {}) => JSON.stringify({summary: 'S', reason: 'R', findings: [],
  verification: 'V', blast_radius: {level: 'one_case', evidence: []},
  likelihood: {level: 'low', reason: 'One tutorial.'},
  coverage: {existing_regression_exercises_change: 'yes', new_test: false}, human_checks: [],
  automated_checks: [], ...extra});

test('second review report is validated, escaped and applies the path floor', () => {
  const raw = lowReport({summary: 'Ping @someone <b>x</b>'});
  const body = formatSecond({pr, coverage: {status: 'complete', omitted: []}, floor: 'HIGH'}, raw);
  assert.ok(body.startsWith(`${marker}\n## Second independent AI review`));
  assert.match(body, /gpt-6-astra/);
  assert.match(body, /\*\*Risk: HIGH\*\*/);
  assert.ok(!body.includes('@someone') && !body.includes('<b>'));
  assert.match(body, /components give LOW; automatic floor HIGH applies/);
  assert.ok(!body.includes('Required for HIGH risk'));
  assert.throws(() => formatSecond({pr, coverage: {status: 'complete', omitted: []}, floor: 'LOW'},
    '{"risk":"LOW"}'));
  // The fixed checks triggered by the diff are listed in the second review too.
  const triggered = [{id: 'parallel', check: 'Run in parallel.', pass_criterion: 'Same.',
    locations: [{file: 'src/a.C', line: 3}], count: 1}];
  const withChecks = formatSecond({pr, coverage: {status: 'complete', omitted: []}, floor: 'LOW',
    triggered}, raw);
  assert.match(withChecks, /\*\*Risk: LOW\*\*/);
  assert.match(withChecks, /- Fixed check \*\*parallel\*\* \(src\/a\\\.C:3\): Run in parallel\./);
});

const report = lowReport();

test('Fable second review runs the CI analysis with separate system and untrusted data', async () => {
  const dir = fs.mkdtempSync(path.join(os.tmpdir(), 's4f-fable-'));
  let seen;
  const analyse = async ({core}, env) => {
    seen = {env, input: JSON.parse(fs.readFileSync(inputFile(env), 'utf8'))};
    core.setOutput('report', report);
    core.setOutput('conclusion', 'success');
    core.setOutput('telemetry', JSON.stringify({served_model: 'claude-fable-5-2'}));
  };
  const c = await collect(7, fakeApi());
  const result = await runFable(c, dir, {ANTHROPIC_API_KEY: 'k', OTHER: 'x'}, analyse);
  assert.equal(result, report);
  assert.equal(seen.env.CLAUDE_REVIEW_MODEL, 'claude-fable-5-2');
  assert.equal(seen.env.CLAUDE_REVIEW_EFFORT, 'high');
  assert.equal(seen.env.OTHER, undefined);
  assert.equal(seen.input.system + '\n\n' + seen.input.data, c.prompt);
});

test('Fable second review needs a key; analysis failure and any fallback model fail', async () => {
  const dir = fs.mkdtempSync(path.join(os.tmpdir(), 's4f-fable-'));
  const c = await collect(7, fakeApi());
  await assert.rejects(runFable(c, dir, {}, async () => {}), /ANTHROPIC_API_KEY/);
  await assert.rejects(runFable(c, dir, {ANTHROPIC_API_KEY: 'k'}, async ({core}) => {
    core.setOutput('conclusion', 'failure');
    core.setFailed('AI analysis failed: timeout');
  }), /timeout/);
  await assert.rejects(runFable(c, dir, {ANTHROPIC_API_KEY: 'k'}, async ({core}) => {
    core.setOutput('report', report);
    core.setOutput('conclusion', 'success');
    core.setOutput('telemetry', JSON.stringify({served_model: 'claude-opus-5-5'}));
  }), /fallback model claude-opus-5-5 answered.*not an independent second review/);
});

test('Fable second review comment names the model and the weaker independence', () => {
  const body = formatSecond({pr, coverage: {status: 'complete', omitted: []}, floor: 'HIGH'},
    report, fable);
  assert.match(body, /Model: claude-fable-5-2 \(Anthropic Messages API\); effort: high/);
  assert.match(body, /shares its model family/);
  assert.ok(!body.includes('gpt-6-astra'));
});

test('options are parsed strictly; a mistyped option never changes the reviewer silently', () => {
  assert.deepEqual(parseArgs(['726']), {model: 'astra', post: false, trustedRef: null, number: 726});
  assert.equal(parseArgs(['726', '--model', 'fable', '--post']).model, 'fable');
  assert.equal(parseArgs(['--model=fable', '726']).model, 'fable');
  assert.equal(parseArgs(['726', '--trusted-ref=test-branch']).trustedRef, 'test-branch');
  for (const bad of [[], ['726', '--modle', 'fable'], ['726', '--model'], ['726', '--model=opus'],
    ['726', '727'], ['726', '--Post'], ['abc']]) {
    assert.equal(parseArgs(bad), null, bad.join(' '));
  }
});

test('a second review never changes the ai-risk label; disputed follows agreement', () => {
  assert.equal(disputeChange(['bug'], ['HIGH']), null);  // no CI report yet
  assert.equal(disputeChange(['ai-risk: medium', 'bug'], ['MEDIUM']), null);
  assert.equal(disputeChange(['ai-risk: medium'], ['HIGH']), 'add');
  assert.equal(disputeChange(['ai-risk: medium'], ['MEDIUM', 'LOW']), 'add');
  assert.equal(disputeChange(['ai-risk: medium', 'ai-risk: disputed'], ['HIGH']), null);
  // A rerun that now agrees clears it.
  assert.equal(disputeChange(['ai-risk: medium', 'ai-risk: disputed'], ['MEDIUM']), 'remove');
  assert.equal(disputeChange(['ai-risk: low', 'ai-review: incomplete'], ['HIGH']), 'add');
  // Ambiguous label state: leave it to the next CI report.
  assert.equal(disputeChange(['ai-risk: low', 'ai-risk: high'], ['HIGH']), null);
});
