// Trusted base-branch code only. PR material is data, never executable code.
const fs = require('node:fs');
const os = require('node:os');
const nodePath = require('node:path');
const risks = ['LOW', 'MEDIUM', 'HIGH'];
// The model does not choose the risk. It reports three components (#787
// follow-up) and the publisher computes the label from them (componentRisk).
const blastLevels = ['none', 'one_case', 'opt_in', 'default_some', 'default_many', 'trust_boundary'];
const likelihoodLevels = ['low', 'med', 'high'];
const coverageAnswers = ['yes', 'no', 'unknown'];
// Size limits, in characters, for every model-written field. They are chosen so
// that ANY report the schema accepts also passes validate() and can be
// published (see maxReportBytes and fitComment); a schema-valid report is never
// discarded for its size.
// human_checks are design decisions for maintainers; automated_checks are
// mechanical checks that CI or an agent can do. Their combined size is set by
// the 128 KiB budget below (maxReportBytes).
const limits = {summary: 2000, reason: 1000, verification: 2000, file: 300,
  claim: 800, evidence: 1200, suggested_check: 600, findings: 10,
  blastEvidence: 3, note: 200, likelihood: 400,
  checks: 4, checkFile: 200, decision: 400, consequence: 250, options: 200,
  automated: 3, check: 300};
const nullableText = max => ({type: ['string', 'null'], minLength: 1, maxLength: max});
const nullableLine = {type: ['integer', 'null'], minimum: 1};
const text = max => ({type: 'string', minLength: 1, maxLength: max});
const findingProperties = {
  kind: {type: 'string', enum: ['defect', 'risk', 'question']},
  severity: {type: 'string', enum: ['blocking', 'important', 'minor']},
  category: {type: 'string', enum: ['numerics', 'architecture', 'compatibility',
    'verification', 'security', 'build', 'style']},
  file: nullableText(limits.file),
  line: nullableLine,
  ...Object.fromEntries(['claim', 'evidence', 'suggested_check'].map(key => [key, text(limits[key])]))
};
const blastEvidenceProperties = {file: text(limits.file), line: nullableLine, note: text(limits.note)};
// A decision only a maintainer can make: where it shows, why it matters and,
// when useful, the options.
const checkProperties = {
  decision: text(limits.decision),
  file: text(limits.checkFile),
  line: nullableLine,
  consequence: text(limits.consequence),
  options: nullableText(limits.options)
};
// A mechanical check for CI or an agent: run, build, compare, confirm a value.
const automatedProperties = {
  check: text(limits.check),
  file: nullableText(limits.checkFile),
  line: nullableLine
};
const object = properties => ({type: 'object', additionalProperties: false,
  required: Object.keys(properties), properties});
const reportProperties = {
  ...Object.fromEntries(['summary', 'reason', 'verification'].map(key => [key, text(limits[key])])),
  blast_radius: object({
    level: {type: 'string', enum: blastLevels},
    evidence: {type: 'array', maxItems: limits.blastEvidence, items: object(blastEvidenceProperties)}
  }),
  likelihood: object({level: {type: 'string', enum: likelihoodLevels}, reason: text(limits.likelihood)}),
  coverage: object({
    existing_regression_exercises_change: {type: 'string', enum: coverageAnswers},
    new_test: {type: 'boolean'}
  }),
  findings: {type: 'array', maxItems: limits.findings, items: object(findingProperties)},
  human_checks: {type: 'array', maxItems: limits.checks, items: object(checkProperties)},
  automated_checks: {type: 'array', maxItems: limits.automated, items: object(automatedProperties)}
};
const schema = object(reportProperties);
// Most model-written characters a schema-valid report can hold (41,600).
const maxReportChars = limits.summary + limits.reason + limits.verification +
  limits.findings*(limits.file + limits.claim + limits.evidence + limits.suggested_check) +
  limits.blastEvidence*(limits.file + limits.note) + limits.likelihood +
  limits.checks*(limits.checkFile + limits.decision + limits.consequence + limits.options) +
  limits.automated*(limits.check + limits.checkFile);
// The report reaches the publisher as an environment variable, and Linux
// rejects a single variable over 128 KiB. Up to 3 bytes per character (any
// non-ASCII text such as Greek symbols) plus keys, enums and whitespace keeps
// every schema-valid report below that limit.
const maxReportBytes = 3*maxReportChars + 6000;
function exactKeys(data, keys) {
  return data && typeof data === 'object' && !Array.isArray(data) &&
    Object.keys(data).sort().join() === keys.slice().sort().join();
}
function validText(value, max) {
  return typeof value === 'string' && value.trim() && value.length <= max;
}
const nullOr = (value, check) => value === null || check(value);
const validLine = line => nullOr(line, value => Number.isSafeInteger(value) && value >= 1);
// Error messages name the field and limit (never the model's text), so the
// one retry in analyse() can say what to fix.
function validate(raw) {
  if (typeof raw !== 'string' || Buffer.byteLength(raw) > maxReportBytes) throw new Error('Invalid report size');
  const data = JSON.parse(raw);
  if (!exactKeys(data, schema.required)) throw new Error('Invalid report: fields');
  for (const key of ['summary', 'reason', 'verification']) {
    if (!validText(data[key], limits[key])) {
      throw new Error(`Invalid report text: ${key} must be 1 to ${limits[key]} characters`);
    }
  }
  const blast = data.blast_radius;
  if (!exactKeys(blast, ['level', 'evidence']) || !blastLevels.includes(blast.level)) {
    throw new Error(`Invalid blast_radius: level must be one of ${blastLevels.join(', ')}`);
  }
  if (!Array.isArray(blast.evidence) || blast.evidence.length > limits.blastEvidence ||
      blast.evidence.some(item => !exactKeys(item, Object.keys(blastEvidenceProperties)) ||
        !validText(item.file, limits.file) || !validLine(item.line) || !validText(item.note, limits.note))) {
    throw new Error(`Invalid blast_radius.evidence: at most ${limits.blastEvidence} items, each a ` +
      `file (1 to ${limits.file} characters), a line (null or a positive integer) and a note ` +
      `(1 to ${limits.note} characters)`);
  }
  const likelihood = data.likelihood;
  if (!exactKeys(likelihood, ['level', 'reason']) || !likelihoodLevels.includes(likelihood.level) ||
      !validText(likelihood.reason, limits.likelihood)) {
    throw new Error(`Invalid likelihood: level one of ${likelihoodLevels.join(', ')} and a reason ` +
      `of 1 to ${limits.likelihood} characters`);
  }
  const coverage = data.coverage;
  if (!exactKeys(coverage, ['existing_regression_exercises_change', 'new_test']) ||
      !coverageAnswers.includes(coverage.existing_regression_exercises_change) ||
      typeof coverage.new_test !== 'boolean') {
    throw new Error('Invalid coverage: existing_regression_exercises_change yes, no or unknown, ' +
      'and new_test true or false');
  }
  if (!Array.isArray(data.findings) || data.findings.length > limits.findings) {
    throw new Error(`Invalid findings: at most ${limits.findings}`);
  }
  data.findings.forEach((finding, i) => {
    if (!exactKeys(finding, Object.keys(findingProperties))) throw new Error(`Invalid finding: findings[${i}] fields`);
    for (const key of ['kind', 'severity', 'category']) {
      if (!findingProperties[key].enum.includes(finding[key])) {
        throw new Error(`Invalid finding type: findings[${i}].${key}`);
      }
    }
    for (const key of ['claim', 'evidence', 'suggested_check']) {
      if (!validText(finding[key], limits[key])) {
        throw new Error(`Invalid finding text: findings[${i}].${key} must be 1 to ${limits[key]} characters`);
      }
    }
    if (!nullOr(finding.file, value => validText(value, limits.file))) {
      throw new Error(`Invalid file: findings[${i}].file must be null or 1 to ${limits.file} characters`);
    }
    if (!validLine(finding.line)) {
      throw new Error(`Invalid line: findings[${i}].line must be null or a positive integer`);
    }
  });
  if (!Array.isArray(data.human_checks) || data.human_checks.length > limits.checks) {
    throw new Error(`Invalid human_checks: at most ${limits.checks} items`);
  }
  data.human_checks.forEach((check, i) => {
    if (!exactKeys(check, Object.keys(checkProperties)) ||
        !validText(check.decision, limits.decision) || !validText(check.file, limits.checkFile) ||
        !validLine(check.line) || !validText(check.consequence, limits.consequence) ||
        !nullOr(check.options, value => validText(value, limits.options))) {
      throw new Error(`Invalid human_checks[${i}]: decision 1 to ${limits.decision} characters; ` +
        `file 1 to ${limits.checkFile}; line null or a positive integer; consequence 1 to ` +
        `${limits.consequence}; options null or 1 to ${limits.options} characters`);
    }
  });
  if (!Array.isArray(data.automated_checks) || data.automated_checks.length > limits.automated) {
    throw new Error(`Invalid automated_checks: at most ${limits.automated} items`);
  }
  data.automated_checks.forEach((check, i) => {
    if (!exactKeys(check, Object.keys(automatedProperties)) ||
        !validText(check.check, limits.check) ||
        !nullOr(check.file, value => validText(value, limits.checkFile)) || !validLine(check.line)) {
      throw new Error(`Invalid automated_checks[${i}]: check 1 to ${limits.check} characters; ` +
        `file null or 1 to ${limits.checkFile}; line null or a positive integer`);
    }
  });
  return data;
}

// The Messages API's JSON outputs reject length, count and numeric constraints,
// so the schema sent to the API states them in descriptions instead (and uses
// anyOf for nullable fields). validate() still enforces every limit.
const dropped = ['minLength', 'maxLength', 'minItems', 'maxItems', 'minimum'];
function apiSchema(node = schema) {
  if (Array.isArray(node)) return node.map(apiSchema);
  if (!node || typeof node !== 'object') return node;
  const out = {};
  for (const [key, value] of Object.entries(node)) {
    if (!dropped.includes(key)) out[key] = apiSchema(value);
  }
  const notes = [];
  if (node.minLength && node.maxLength) notes.push(`${node.minLength} to ${node.maxLength} characters`);
  else if (node.maxLength) notes.push(`at most ${node.maxLength} characters`);
  if (node.minItems && node.maxItems) notes.push(`${node.minItems} to ${node.maxItems} items`);
  else if (node.maxItems) notes.push(`at most ${node.maxItems} items`);
  if (node.minimum !== undefined) notes.push(`at least ${node.minimum}`);
  if (Array.isArray(node.type)) {
    delete out.type;
    out.anyOf = node.type.map(type => ({type}));
    notes.push('or null');
  }
  if (notes.length) out.description = `Required limit: ${notes.join(', ')}.`;
  return out;
}

// The analysis makes at most two Messages API requests: the second only to
// fix a report that failed validation, or after a transient API error. SDK
// retries and logging are off, so every request is counted and nothing is
// logged; an overall deadline (below the 10-minute step timeout) aborts a
// stalled stream. Structured JSON output only: no tools, no files, no network
// beyond the API. Outputs only a validated report, token counts and fixed
// reason codes; never prompt, model or API error text.
const httpStatus = value => Number.isSafeInteger(value) && value >= 100 && value <= 599 ? value : null;
const analysisReasons = ['authentication_error', 'permission_error', 'rate_limited', 'api_error',
  'connection_error', 'timeout', 'refusal', 'max_tokens', 'invalid_report', 'no_api_key',
  'no_input', 'failed'];
const maxOutputTokens = 40000;
const maxRequests = 2;
const analysisDeadlineMs = 8.5*60*1000;
const silentLogger = {error() {}, warn() {}, info() {}, debug() {}};
const clientOptions = apiKey => ({apiKey, maxRetries: 0, timeout: analysisDeadlineMs,
  logLevel: 'off', logger: silentLogger});
// Streamed errors carry a structured type but no HTTP status.
const errorTypes = {authentication_error: 'authentication_error', permission_error: 'permission_error',
  rate_limit_error: 'rate_limited'};
const transientTypes = ['rate_limit_error', 'overloaded_error', 'api_error'];
const usageKeys = ['input_tokens', 'output_tokens', 'cache_read_input_tokens',
  'cache_creation_input_tokens'];
const inputFile = env => nodePath.join(env.RUNNER_TEMP || os.tmpdir(), 'review-input.json');

// Wait before the one transient-error retry: the server's retry-after-ms or
// Retry-After (seconds or HTTP date) when given, else 2 s. Returns null (no
// retry) when the wait would leave under 3 minutes before the deadline.
function retryDelay(error, started, now = Date.now()) {
  const headers = error?.headers;
  let wait = 2000;
  const msHeader = headers?.get?.('retry-after-ms');
  const ms = msHeader ? Number(msHeader) : NaN;
  const after = headers?.get?.('retry-after');
  if (Number.isFinite(ms) && ms >= 0) wait = ms;
  else if (after && Number.isFinite(Number(after))) wait = Number(after)*1000;
  else if (after && Number.isFinite(Date.parse(after))) wait = Math.max(0, Date.parse(after) - now);
  wait = Math.max(0, wait);
  return now + wait < started + analysisDeadlineMs - 3*60*1000 ? wait : null;
}

// A fallback re-runs the request on another model inside the same response.
// When continuing the conversation, thinking from before the last fallback
// boundary must be dropped (refusals-and-fallback: continuing the conversation).
function replayContent(content) {
  const last = content.map(block => block.type).lastIndexOf('fallback');
  return content.filter((block, i) => i > last ||
    !['thinking', 'redacted_thinking'].includes(block.type));
}
// Every sampling attempt, including a declined fallback hop, is in
// usage.iterations when present; otherwise the top-level usage is complete.
function addUsage(total, usage) {
  const parts = Array.isArray(usage?.iterations) && usage.iterations.length ? usage.iterations : [usage];
  for (const part of parts) {
    for (const key of usageKeys) {
      const value = part?.[key];
      if (Number.isSafeInteger(value) && value >= 0) total[key] += value;
    }
  }
}

async function analyse({core}, env = process.env, client = null) {
  const usage = Object.fromEntries(usageKeys.map(key => [key, 0]));
  const outcome = {conclusion: 'failure', reason: 'failed', api_error_status: null,
    served_model: null, attempts: 0};
  const controller = new AbortController();
  const timer = setTimeout(() => controller.abort(), analysisDeadlineMs);
  const started = Date.now();
  let sdk = null;
  // Classify an error by typed SDK class, HTTP status or structured type only.
  const classify = error => {
    if (error?.reason) return {reason: error.reason, transient: false};
    if (sdk && error instanceof sdk.APIUserAbortError) return {reason: 'timeout', transient: false};
    if (sdk && error instanceof sdk.APIConnectionTimeoutError) return {reason: 'timeout', transient: true};
    if (sdk && error instanceof sdk.APIConnectionError) return {reason: 'connection_error', transient: true};
    if (sdk && error instanceof sdk.APIError) {
      const status = httpStatus(error.status);
      outcome.api_error_status = status;
      const reason = status ?
        {401: 'authentication_error', 403: 'permission_error', 429: 'rate_limited'}[status] || 'api_error' :
        errorTypes[error.type] || 'api_error';
      const transient = status ? [408, 409, 429].includes(status) || status >= 500 :
        transientTypes.includes(error.type);
      return {reason, transient};
    }
    return {reason: 'failed', transient: false};
  };
  try {
    if (!env.ANTHROPIC_API_KEY) throw Object.assign(new Error('no key'), {reason: 'no_api_key'});
    let input;
    try {
      input = JSON.parse(fs.readFileSync(inputFile(env), 'utf8'));
    } catch {
      throw Object.assign(new Error('no input'), {reason: 'no_input'});
    }
    if (typeof input?.system !== 'string' || typeof input?.data !== 'string') {
      throw Object.assign(new Error('no input'), {reason: 'no_input'});
    }
    sdk = require('@anthropic-ai/sdk');
    client ||= new sdk.Anthropic(clientOptions(env.ANTHROPIC_API_KEY));
    const messages = [{role: 'user', content: input.data}];
    for (;;) {
      outcome.attempts++;
      const canRetry = () => outcome.attempts < maxRequests &&
        Date.now() - started < analysisDeadlineMs - 3*60*1000;
      let response;
      try {
        // Server-side fallback: if the model declines for safety reasons, the
        // API re-runs the request on a fallback model in the same call.
        response = await client.beta.messages.stream({
          model: env.CLAUDE_REVIEW_MODEL, max_tokens: maxOutputTokens,
          betas: ['server-side-fallback-2026-07-01'], fallbacks: 'default',
          output_config: {effort: env.CLAUDE_REVIEW_EFFORT,
            format: {type: 'json_schema', schema: apiSchema()}},
          system: input.system, messages
        }, {signal: controller.signal}).finalMessage();
      } catch (error) {
        const wait = classify(error).transient && canRetry() ? retryDelay(error, started) : null;
        if (wait === null) throw error;
        await new Promise(resolve => setTimeout(resolve, wait));
        if (controller.signal.aborted) throw error;
        outcome.api_error_status = null;
        continue;
      }
      addUsage(usage, response.usage);
      if (/^[a-z0-9.-]{1,64}$/.test(response.model || '')) outcome.served_model = response.model;
      if (response.stop_reason === 'refusal') throw Object.assign(new Error('refusal'), {reason: 'refusal'});
      if (response.stop_reason === 'max_tokens') throw Object.assign(new Error('max_tokens'), {reason: 'max_tokens'});
      const text = response.content.filter(block => block.type === 'text').map(block => block.text).join('');
      try {
        validate(text);
        core.setOutput('report', text);
        outcome.conclusion = 'success';
        outcome.reason = null;
        return;
      } catch (error) {
        if (!canRetry()) throw Object.assign(new Error('invalid report'), {reason: 'invalid_report'});
        // Name the failed check; the message never contains model text.
        const check = error instanceof SyntaxError ? 'the output was not valid JSON' : error.message;
        messages.push({role: 'assistant', content: replayContent(response.content)},
          {role: 'user', content: `The report failed validation: ${check}. Return the complete ` +
            'report again as JSON matching the schema, keeping every field within the limits ' +
            'stated in the schema descriptions.'});
      }
    }
  } catch (error) {
    if (!sdk) { try { sdk = require('@anthropic-ai/sdk'); } catch { /* Not installed. */ } }
    outcome.reason = controller.signal.aborted ? 'timeout' : classify(error).reason;
    core.setFailed(`AI analysis failed: ${outcome.reason}` +
      (outcome.api_error_status ? ` (HTTP ${outcome.api_error_status})` : ''));
  } finally {
    clearTimeout(timer);
    core.setOutput('conclusion', outcome.conclusion);
    core.setOutput('telemetry', JSON.stringify({failure_reason: outcome.reason,
      api_error_status: outcome.api_error_status, served_model: outcome.served_model,
      attempts: outcome.attempts, usage}));
  }
}

// Render model-controlled text as inert content inside fixed report formatting.
// `max` shortens the raw text first (never an escape sequence); see fitComment.
function plain(value, max = Infinity) {
  if (value.length > max) value = Array.from(value).slice(0, max).join('') + '…';
  return value.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;')
    .replace(/@/g, '@\u200b').replace(/[\\`*_{}[\]()#+.!|~-]/g, '\\$&')
    .replace(/[\r\n]+/g, ' ');
}
function classifyRisk(proposed, floor) {
  if (!risks.includes(proposed) || !risks.includes(floor)) return 'HIGH';
  return risks[Math.max(risks.indexOf(proposed), risks.indexOf(floor))];
}
// The risk the components give, before the automatic floor. Rules:
// - HIGH: the trust boundary, or default behaviour of many cases changes with
//   at least medium likelihood;
// - LOW: no behaviour change or one case only, or an opt-in addition or a
//   default change to a limited set of cases (`default_some`) that is
//   unlikely to be wrong and is exercised by a regression case or a new test;
// - otherwise MEDIUM.
// `default_many` needs file:line evidence of the default change; without it
// the report is treated as `default_some` for the HIGH rule and says so. It
// is never LOW: missing evidence must not lower the label below what the
// cited `default_many` gives (MEDIUM with low likelihood).
function coverageExercised(coverage) {
  return coverage.existing_regression_exercises_change === 'yes' || coverage.new_test === true;
}
// A citation of the default change: a file and a line.
const citesLine = blast => blast.evidence.some(item => item.line !== null);
function componentRisk({blast_radius: blast, likelihood, coverage}) {
  const level = blast.level === 'default_many' && !citesLine(blast) ? 'default_some' : blast.level;
  if (level === 'trust_boundary') return 'HIGH';
  if (level === 'default_many' && likelihood.level !== 'low') return 'HIGH';
  if (level === 'none' || level === 'one_case') return 'LOW';
  if (['opt_in', 'default_some'].includes(blast.level) && likelihood.level === 'low' &&
      coverageExercised(coverage)) return 'LOW';
  return 'MEDIUM';
}
// The published risk: the components' risk raised to the automatic floor.
function reportRisk(data, floor) {
  return classifyRisk(componentRisk(data), floor);
}
// Automatic floors. Only the trust boundary (CI, agent configuration, the
// published images and the contribution rules) has a floor, HIGH, because a
// PR there could steer the model or the workflow. Everything else floors at
// LOW: the components decide, with referenceRisk (MEDIUM) as a backstop.
function pathRisk(path) {
  if (/^(\.github\/|\.claude\/|\.agents\/|\.docker\/)/.test(path) ||
      ['CONTRIBUTING.md', '.dockerignore'].includes(path) ||
      /(^|\/)(CLAUDE(\.local)?\.md|AGENTS\.md|SECURITY\.md|CODEOWNERS|\.gitmodules|\.mcp\.json|\.claude\.json)$/.test(path)) {
    return 'HIGH';
  }
  return 'LOW';
}
// A PR that changes existing regression references in at least this many
// tutorials is at least MEDIUM. The components decide whether it is HIGH: such
// changes range from new defaults for many cases to re-recorded values.
const referenceTutorials = 2;
// An existing tutorial regressionTest.sh that loses a non-comment line holding
// a number (a reference value or tolerance), or whose patch is not available.
function changesReference(file) {
  if (!/^tutorials\/.+\/regressionTest\.sh$/.test(file.filename) ||
      !['modified', 'renamed', 'changed'].includes(file.status)) return false;
  if (typeof file.patch !== 'string') return true;
  return file.patch.split('\n').some(line =>
    /^-(?!--)/.test(line) && !/^-\s*#/.test(line) && /\d/.test(line));
}
function referenceRisk(files) {
  return files.filter(changesReference).length >= referenceTutorials ? 'MEDIUM' : 'LOW';
}
function riskFloor(files) {
  return files.reduce((floor, file) => [file.filename, file.previous_filename].filter(Boolean)
    .reduce((risk, path) => classifyRisk(pathRisk(path), risk), floor), referenceRisk(files));
}
// A partial report did not see every patch, so its components say nothing
// about the files left out. Unless each of them is documentation (Markdown,
// images, PDFs) or tutorial data (meshes, fields, CSV and similar under
// tutorials/), the risk is at least MEDIUM, whatever the reviewed files give.
// Tutorial data is a file with a data extension, or a field or mesh file in
// a 0/, 0.orig/ or polyMesh/ directory (no extension, or .gz), and never an
// All* script. A script or source is not data, whatever its directory.
// A renamed file counts by both its names. The collector records the result
// as `unreviewed_code` in the coverage, as it alone has the old names; the
// paths in the coverage are checked as well.
const documentationFile = /\.(md|png|jpe?g|gif|svg|webp|eps|pdf)$/i;
const dataExtension = /\.(csv|dat|xy|vtk|vtu|vtp|stl|obj|msh)$/i;
const fieldOrMeshFile = /(^|\/)(polyMesh|0|0\.orig)\/(.+\/)?[^/.]+(\.gz)?$/;
const isDocumentationOrData = path => documentationFile.test(path) ||
  (path.startsWith('tutorials/') && !/(^|\/)All[^/]*$/.test(path) &&
    (dataExtension.test(path) || fieldOrMeshFile.test(path)));
const omitsCode = paths => paths.some(path => !isDocumentationOrData(path));
function unreviewedCode(coverage) {
  return coverage?.status === 'partial' && (coverage.unreviewed_code === true ||
    omitsCode(coverage.omitted.map(item => item.path)));
}
function coverageRisk(coverage) {
  return unreviewedCode(coverage) ? 'MEDIUM' : 'LOW';
}
// The floor a report applies: the path floor raised by coverageRisk. A
// missing or invalid path floor is passed on unchanged, so the report still
// shows it as unavailable (and classifyRisk treats it as HIGH).
function reportFloor(pathFloor, coverage) {
  return risks.includes(pathFloor) ? classifyRisk(pathFloor, coverageRisk(coverage)) : pathFloor;
}

// Deterministic domain checks. Each fires on a pattern in the changed lines
// of C/C++ sources (or Make lists), or on a file name, and adds one required
// item to the checks for CI or an agent, whatever the model wrote: they are
// mechanical (run, build, read the code). `fork_portability` also adds a
// decision for the maintainers, because whether every fork must behave the
// same is a design choice, not a fact a build settles. They target what human
// reviewers caught and the AI reviews missed: empty processors in parallel
// (#715, #792), references to temporaries (#765, #779), behaviour on the other
// forks (#792), restart against a continuous run (#740, #791) and the minimum
// PETSc version (#790). The patterns are deliberately narrow; a check that
// fires on every PR would be ignored.
const cxxFile = /\.(C|H|c|h|cc|hh|cpp|hpp|cxx|hxx)$/;
const sourceFile = path => cxxFile.test(path) || /(^|\/)Make\/(files|options)[^/]*$/.test(path);
// Lines over maxScanLength are skipped: style limits code lines to 80
// characters, and the cap keeps every pattern test cheap on crafted input.
const maxScanLength = 400;
const codeLine = text => text.length <= maxScanLength && !/^\s*(\/\/|\/\*|\*)/.test(text);
const domainChecks = [
  {id: 'parallel', sides: '+',
    pattern: /(^|[^\w.])(reduce|returnReduce|gSum|gSumMag|gMax|gMin|gAverage)\s*\(|\bU?Pstream::(gather|scatter|gatherList|scatterList|combineGather|combineScatter|listCombineGather|listCombineScatter|broadcast|exchange)\b|\bPstreamBuffers\b/,
    check: 'Run the changed code in parallel, with a decomposition that leaves at least one ' +
      'processor with no cells (or no faces on the changed patch).',
    pass: 'it neither hangs nor fails, and matches the serial result to solver tolerance.'},
  {id: 'dangling_reference', sides: '+',
    // A primitiveMesh (`mesh.faceCentres()`) returns a reference; a patch
    // returns a temporary.
    pattern: /\bconst\b[^=;(){}]*&\s*\w+\s*=[^;]*((?<!\bmesh(\(\))?)\.(faceCentres|faceAreas|faceCellCentres|faceNormals|nf|delta|patchInternalField|patchNeighbourField|subField|component)\s*\(|\)\s*\(\s*\)\s*;)/,
    check: 'Check each `const ...&` that binds a function result here: it must refer to an object ' +
      'that outlives it, not to a temporary (a returned `tmp`, `SubField` or field).',
    pass: 'every such reference binds a stored or named object, or the code holds a copy.'},
  // Fork guards are in most new classes, so only these signals count: a fork
  // guard removed, or one fork's own guard (.com or .org) added to an existing
  // file; and a Make list changed for one side only (`files.foamextend`
  // without `files.openfoam` or `files`, or the reverse).
  {id: 'fork_portability',
    removed: /^\s*#\s*(if|ifdef|ifndef|elif)\b.*\b(OPENFOAM(_COM|_ORG|_NOT_EXTEND)?|FOAMEXTEND)\b/,
    addedToExisting: /^\s*#\s*(if|ifdef|ifndef|elif)\b.*\bOPENFOAM_(COM|ORG)\b/,
    makeTwin: true,
    check: 'Compare the OpenFOAM.com, OpenFOAM.org and foam-extend sides of the changed `#if` ' +
      'blocks, or the `Make` list changed for one fork only, and run an affected case on each fork.',
    pass: 'each fork gets the behaviour the maintainers decided on. CI compiling each fork is not enough.',
    decision: 'Decide whether this change must behave the same on OpenFOAM.com, OpenFOAM.org and ' +
      'foam-extend, or whether a fork-specific difference or a missing fork is acceptable.',
    consequence: 'users of one fork would silently get different results or no feature.',
    options: 'the same behaviour on every fork; or a stated, documented limitation.'},
  // Old-old time levels, stored or written state, the time state and
  // restart code; not every use of oldTime().
  {id: 'restart', sides: '+',
    pattern: /\.oldTime\(\)\s*\.oldTime\(\)|\b(storeOldTimes?|writeObject|writeOpt)\s*\(|"uniform"|uniform\/time"|\b\w*[Rr]estart\w*\s*[(_]/,
    check: 'Run an affected case continuously, and again stopped part-way and restarted from ' +
      'a written time.',
    pass: 'the restarted run matches the continuous run at the end time to solver tolerance.'},
  {id: 'petsc_version', sides: '+',
    pattern: /PETSC_VERSION\w*/,
    check: 'Build with the oldest PETSc version solids4foam supports and with the newest, for ' +
      'example with the manual `buildAndTest-petscVersions.yml` workflow; regular CI does not ' +
      'cover the version range.',
    pass: 'both build, and the minimum PETSc version is stated in the PR or the docs.'}
];
const maxCheckLocations = 3;
// Changed lines of a unified diff: [{side: '+' or '-', line (in the new
// file; for a removed line, where it was), text}]. An assignment split
// after `=` is joined with its next line on the same side, so a declaration
// wrapped at 80 characters is scanned as one statement.
function changedLines(patch) {
  const out = [];
  let line = 0;
  for (const raw of (typeof patch === 'string' ? patch : '').split('\n')) {
    const hunk = raw.match(/^@@ -\d+(?:,\d+)? \+(\d+)(?:,\d+)? @@/);
    if (hunk) { line = Number(hunk[1]); continue; }
    const side = raw[0];
    if (side !== '+' && side !== '-') {
      if (side === ' ') line++;
      continue;
    }
    const text = raw.slice(1);
    const last = out[out.length - 1];
    if (last?.side === side && last.open && last.text.length + text.length <= maxScanLength) {
      last.text += ' ' + text.trim();
    } else {
      out.push({side, line, text});
    }
    out[out.length - 1].open = /=\s*$/.test(text);
    if (side === '+') line++;
  }
  return out.map(({side, line: at, text: t}) => ({side, line: at, text: t}));
}
// The checks the PR's files trigger, in domainChecks order, each with up to
// maxCheckLocations locations ({file, line}) and a total count.
// A Make list changed for foam-extend only, or for OpenFOAM only.
function oneSidedMakeList(path, changed) {
  const list = path.match(/^(.*\/)?Make\/([^/.]+)\.(foamextend|openfoam)$/);
  if (!list) return false;
  const dir = `${list[1] || ''}Make/${list[2]}`;
  return list[3] === 'foamextend' ? !changed.has(`${dir}.openfoam`) && !changed.has(dir) :
    !changed.has(`${dir}.foamextend`);
}
function triggeredChecks(files) {
  const found = new Map();
  const hit = (check, file, line) => {
    if (!found.has(check.id)) found.set(check.id, []);
    found.get(check.id).push({file, line});
  };
  const changed = new Set(files.map(file => file.filename));
  const existing = file => ['modified', 'renamed', 'changed'].includes(file.status);
  for (const file of files) {
    for (const check of domainChecks) {
      if (check.makeTwin && oneSidedMakeList(file.filename, changed)) {
        hit(check, file.filename, null);
        continue;
      }
      if (!sourceFile(file.filename)) continue;
      const lineHit = changedLines(file.patch).find(item => codeLine(item.text) && (
        check.pattern ? check.sides.includes(item.side) && check.pattern.test(item.text) :
          item.side === '-' ? check.removed.test(item.text) :
            existing(file) && check.addedToExisting.test(item.text)));
      if (lineHit) hit(check, file.filename, lineHit.line);
    }
  }
  return domainChecks.filter(check => found.has(check.id)).map(check => ({id: check.id,
    check: check.check, pass_criterion: check.pass,
    ...(check.decision ? {decision: check.decision, consequence: check.consequence,
      options: check.options} : {}),
    locations: found.get(check.id).slice(0, maxCheckLocations), count: found.get(check.id).length}));
}

// The human checklist holds design decisions only. The publisher leaves out
// process and policy text (the fixed "Review process" section states it) and
// what CI already covers, and moves mechanical items (run, build, compare,
// confirm a value, check that X equals Y) to the checks for CI or an agent.
// Whether a decision re-opens a choice the PR body justifies is left to the
// instructions: the publisher cannot judge it.
const boilerplate = [
  /second (independent )?(AI )?review|two-reviewer|independent (technical )?assessments?|\bwelcome\b|\bcore (maintainers?|developers?)\b|\bwho (approves|merges)\b|\b(approv(e|es|al|als|ing)|merg(e|es|ing))\b[^.]{0,40}\b(PR|pull request|this change|maintainers?|developers?|reviewers?)\b/i,
  /\bmarkdownlint\b|trailing whitespace|\blink check/i,
  /\bCHANGELOG\b[^.]*\b(Unreleased|section|placement|placed|sits|heading)\b/i,
  /\b(CI|builds?|compiles?|compilation)\b[^.]{0,80}\b(pass|passes|passing|green|succeeds?|cleanly)\b/i,
  /\bbuilds? (cleanly |successfully )?(on|across|for|with)\b[^.]{0,60}\b(foam-extend|OpenFOAM|variants?|forks?)\b/i,
  /\b(regression (suite|tests?)|Alltest(-regression)?)\b[^.]{0,40}\b(pass|passes|green)\b/i
];
// Mechanical: starts with a verification verb, or asks whether the code
// builds or runs, or whether a result matches a reference. Only unambiguous
// requests move: a decision phrased as one ("Decide whether support on 4
// ranks only is an acceptable limitation", "Decide whether requiring PETSc
// is acceptable", "Decide whether a tolerance of 1e-4 is acceptable") stays;
// runs on N ranks and builds move only when not phrased as a decision.
const mechanicalVerb = /^\W*(please\s+)?(re-?run|run|build|compile|test|compare|verify|check|confirm|ensure|measure|plot|grep|search|execute|reproduce|benchmark|profile|validate|inspect|examine|audit)\b/i;
const asksFact = [
  /\bwhether\s+(it|this|that|they|the\s+[\w-]+(\s+[\w-]+)?)\s+(still\s+)?(builds?|compiles?|runs?|passes|hangs?|converges?)\b/i,
  /\b(match(es)?|equals?|agrees? with|is within|reproduces?)\b[^.]{0,80}\b(reference|serial|analytical|continuous|expected|paper|published|benchmark|previous|development)\b/i
];
const mechanicalUnlessDecision = [
  /\b(on|with|across|using)\s+\d+\s+(MPI\s+)?(ranks?|processors?|procs?|cores?|processes)\b/i,
  /\b(build|compile)\s+(it|this|that|the|on|against)\b|\b(builds?|compiles?)\s+(on|with|against|cleanly|successfully)\b/i
];
const phrasedAsDecision = /^\W*(decide|choose|agree)\b/i;
function checkRoute(check) {
  const text = check.decision;
  if (boilerplate.some(pattern => pattern.test(text))) return 'drop';
  if (mechanicalVerb.test(text) || asksFact.some(pattern => pattern.test(text)) ||
      (!phrasedAsDecision.test(text) && mechanicalUnlessDecision.some(pattern => pattern.test(text)))) {
    return 'move';
  }
  return 'keep';
}
const keptCheck = check => checkRoute(check) === 'keep';
function formatChecklist(data, triggered, text) {
  const location = (file, line) => text(file) + (line === null ? '' : `:${line}`);
  const fixedLocations = c => c.locations.map(l => location(l.file, l.line)).join(', ') +
    (c.count > c.locations.length ? ` and ${c.count - c.locations.length} more` : '');
  const routed = data.human_checks.map(c => ({c, route: checkRoute(c)}));
  const kept = routed.filter(r => r.route === 'keep').map(r => r.c);
  const moved = routed.filter(r => r.route === 'move').map(r => r.c);
  const left = routed.filter(r => r.route === 'drop').length;
  const decisions = kept.map(c => `- [ ] ${location(c.file, c.line)}: ${text(c.decision)}` +
    ` **Why it matters:** ${text(c.consequence)}` +
    (c.options === null ? '' : ` **Options:** ${text(c.options)}`));
  const fixedDecisions = (triggered || []).filter(c => c.decision).map(c =>
    `- [ ] Fixed check **${c.id}** (${fixedLocations(c)}): ${c.decision} **Why it matters:** ` +
    `${c.consequence} **Options:** ${c.options}`);
  const agentItems = [
    ...(triggered || []).map(c => `- Fixed check **${c.id}** (${fixedLocations(c)}): ${c.check} **Pass if:** ` +
      c.pass_criterion),
    ...data.automated_checks.map(c => '- ' + (c.file === null ? 'PR-wide' : location(c.file, c.line)) +
      `: ${text(c.check)}`),
    ...moved.map(c => `- ${location(c.file, c.line)} (moved from the reviewer's decisions): ` +
      `${text(c.decision)} **Why it matters:** ${text(c.consequence)}` +
      (c.options === null ? '' : ` **Options:** ${text(c.options)}`))];
  const notes = [
    moved.length ? `${moved.length} reviewer item${moved.length === 1 ? '' : 's'} moved to the ` +
      'checks for CI or an agent: they verify a fact rather than need a decision.' : '',
    left ? `${left} reviewer item${left === 1 ? '' : 's'} left out: covered by CI or the review ` +
      'process.' : ''].filter(Boolean);
  return '### Decisions for human reviewers\n\n' +
    (decisions.length || fixedDecisions.length ? [...decisions, ...fixedDecisions].join('\n') :
      '_No design decision identified: no interface, default, precedent, compatibility or scope ' +
        'question needs a core developer._') +
    (notes.length ? `\n\n_${notes.join(' ')}_` : '') +
    '\n\n### Checks for CI or an agent (not for human reviewers)\n\n' +
    '<details><summary>Mechanical checks a CI job or an AI agent with a checkout can do: ' +
    `${agentItems.length} item${agentItems.length === 1 ? '' : 's'}</summary>\n\n` +
    (agentItems.length ? agentItems.join('\n') : '_None._') +
    (triggered === null ? '\n\n_The fixed checks required by the diff could not be computed: ' +
      'the PR file list was unavailable._' : '') +
    '\n\n</details>';
}
function formatComponents(data, floor, text) {
  const blast = data.blast_radius;
  const computed = componentRisk(data);
  const risk = classifyRisk(computed, floor);
  const evidence = blast.evidence.map(e => text(e.file) + (e.line === null ? '' : `:${e.line}`) +
    ` (${text(e.note)})`).join('; ');
  const cov = data.coverage;
  return `**Risk: ${risk}** (` + (risk === computed ?
    `from the components below; automatic floor: ${risks.includes(floor) ? floor : 'HIGH, unavailable'})` :
    `components give ${computed}; automatic floor ${risks.includes(floor) ? floor : 'HIGH, unavailable'} applies)`) +
    `\n\n- Blast radius: ${blast.level}` + (evidence ? `. Evidence: ${evidence}` : '') +
    (blast.level === 'default_many' && !citesLine(blast) ?
      ' (no file:line evidence of the default change, so counted as default_some)' : '') +
    `\n- Likelihood of a defect: ${data.likelihood.level}. ${text(data.likelihood.reason)}` +
    `\n- Coverage: an existing regression case exercises the change: ` +
    `${cov.existing_regression_exercises_change}; new test: ${cov.new_test ? 'yes' : 'no'}`;
}
function formatAssessment(data, floor, triggered = [], max = Infinity) {
  const text = value => plain(value, max);
  const findings = data.findings.map(f => {
    const location = f.file === null ? 'PR-wide' : text(f.file) + (f.line === null ? '' : `:${f.line}`);
    return `- **${f.severity} ${f.kind} / ${f.category}** (${location})\n` +
      `  - Claim: ${text(f.claim)}\n  - Evidence: ${text(f.evidence)}\n` +
      `  - Suggested check: ${text(f.suggested_check)}`;
  }).join('\n');
  return `**Status: analysis completed. Advisory only; no approval.**\n\n` +
    (max === Infinity ? '' : '_Some report text was shortened to fit the GitHub comment ' +
      'size limit; no finding was removed._\n\n') +
    formatComponents(data, floor, text) +
    `\n\n${text(data.reason)}\n\n### Summary\n\n${text(data.summary)}\n\n### Findings\n\n` +
    (findings || 'No actionable issue identified in the supplied evidence.') +
    `\n\n### Verification evidence and limits\n\n${text(data.verification)}\n\n` +
    formatChecklist(data, triggered, text) +
    '\n\nContributing reviewer: what did you independently check? ' +
    'Use this standard AI report; core developers decide approval and merging.';
}

// The core developers, from .github/review/core-developers.json: the single
// record of who they are. Like the instructions and the skill, the file is
// read from the trusted base-branch checkout (see the workflow), never from
// the PR, so a PR cannot change its own requirement. The report states the
// general policy in any case and never names anyone; the file only lets it
// add how many approving reviews this PR needs. A missing or invalid file
// leaves the general policy alone rather than failing the report.
const coreDevelopersPath = '.github/review/core-developers.json';
const maxCoreDevelopers = 20;
// GitHub logins: 1-39 alphanumerics or single hyphens, not at either end.
const validLogin = value => typeof value === 'string' &&
  /^[A-Za-z0-9](?:[A-Za-z0-9]|-(?=[A-Za-z0-9])){0,38}$/.test(value);
function parseCoreDevelopers(raw) {
  if (typeof raw !== 'string' || raw.length > 4000) return null;
  let data;
  try { data = JSON.parse(raw); } catch { return null; }
  if (!exactKeys(data, ['core_developers']) || !Array.isArray(data.core_developers) ||
      !data.core_developers.length || data.core_developers.length > maxCoreDevelopers ||
      !data.core_developers.every(person => exactKeys(person, ['login']) &&
        validLogin(person.login))) return null;
  const logins = data.core_developers.map(person => person.login.toLowerCase());
  return new Set(logins).size === logins.length ? data : null;
}
function readCoreDevelopers(read = readCheckout) {
  try { return parseCoreDevelopers(read(coreDevelopersPath)); } catch { return null; }
}
const approvalPolicy = 'A medium- or high-risk PR needs approving reviews from two core ' +
  'developers who are not its author, or from all of them if fewer than two exist; a low-risk PR needs an approving review from one core developer who is not its author.';
// How many approving reviews this PR needs under that policy, from the number
// of core developers and whether the author is one. Null without a valid
// config or author login.
function approvalRequirement(coreDevelopers, author) {
  if (!coreDevelopers || typeof author !== 'string' || !author) return null;
  const logins = coreDevelopers.core_developers.map(person => person.login.toLowerCase());
  const authorIsCore = logins.includes(author.toLowerCase());
  const others = logins.length - (authorIsCore ? 1 : 0);
  // Low risk always needs one; with no other core developer it cannot be met.
  return {authorIsCore, others, mediumOrHigh: Math.min(2, others), low: 1};
}
const coreCount = n => `${n} core developer${n === 1 ? '' : 's'}`;
function formatRequirement(need) {
  if (!need) return '';
  const who = `the author is ${need.authorIsCore ? '' : 'not '}a core developer`;
  if (!need.others) return ` For this PR, ${who} and no other core developer exists, so no ` +
    'core developer can approve it.';
  const few = need.others < 2 ?
    `, and only ${need.others} ${need.authorIsCore ? 'other ' : ''}exists` : '';
  return ` This PR needs approving reviews from ${coreCount(need.mediumOrHigh)} if its risk is ` +
    `medium or high, and from ${coreCount(need.low)} if it is low (${who}${few}).`;
}

// The fixed process section: the approval policy of CONTRIBUTING.md
// ("Reviewing pull requests", "2. Approvals"). The AI risk label is advisory
// input to it, and a core developer's `risk:` label replaces it. It names nobody,
// so the comment pings nobody.
const secondReviewCommand = (number, fable) =>
  `\`node .github/scripts/secondReview.cjs ${number}${fable ? ' --model fable' : ''} --post\``;
function reviewProcessNotice(number, guide = 'CONTRIBUTING.md', own = null, seconds = [],
  requirement = null) {
  const shown = seconds.length ? `\n\nSecond AI review${seconds.length === 1 ? '' : 's'} of this commit posted by an ` +
    `owner, member or collaborator: ${seconds.join(', ')}` + (own ? `; this report: ${own}. ` +
      (isDisputed(own, seconds) ? `They differ, so the PR is labelled \`${disputedLabel}\`. ` :
        'They agree. ') : '. ') + 'A second review never changes the risk label.' : '';
  return `\n\n### Review process\n\nSee [Reviewing pull requests](${guide}). ` +
    approvalPolicy + formatRequirement(requirement) + ' The risk label is advisory ' +
    `input to this policy: a core developer can set the level with a ${humanLabelList} label, ` +
    'which then decides and which this review never changes. Core developers also decide the ' +
    `level when the PR is labelled \`${disputedLabel}\` or no report assessed the risk. ` +
    'A core developer may run an optional second AI review, which does not see this report: ' +
    `${secondReviewCommand(number, false)} (Codex), or ${secondReviewCommand(number, true)}.` + shown;
}

// Labels show this report's risk in PR lists. A second review never changes
// it; when a maintainer's second review rates the risk differently, the PR
// also gets `ai-risk: disputed`. A failed run only adds `ai-review: incomplete`
// and leaves any existing risk label, which belongs to an earlier commit. The
// workflow replaces only the labels it manages. Labels are read just
// before the update, so a change made during the run is not overwritten blindly.
const riskLabels = {LOW: 'ai-risk: low', MEDIUM: 'ai-risk: medium', HIGH: 'ai-risk: high'};
const incompleteLabel = 'ai-review: incomplete';
const disputedLabel = 'ai-risk: disputed';
// The level set by core developers. These labels are never managed here, so a
// later push keeps them; a disagreement with this report is the two labels
// differing.
const humanRiskLabels = {LOW: 'risk: low', MEDIUM: 'risk: medium', HIGH: 'risk: high'};
const humanLabelList = Object.values(humanRiskLabels).map(name => `\`${name}\``)
  .join(', ').replace(/, ([^,]*)$/, ' or $1');
// The report shows each `risk:` label with who set it, when, and the PR head
// at that time, and warns when the label does not hold up: set by someone who
// is not a core developer (anyone with triage access can add a label), or
// below this report's risk (for example after later pushes to src/ or CI
// files). The label still decides; this review never changes it.
// Who and when come from the issue events: the last `labeled` event of the
// label. The head at that time is the commit of the newest `pull_request`
// workflow run on the PR branch created no later than the event, if that run
// belongs to this PR: GitHub lists the PR on the run (same-repository
// branches), or the commit is among the PR's commits (forks; at most 250 are
// listed). Otherwise the head is unknown, never an older run's commit. Each
// part is null when it cannot be read.
async function humanLabelHistory(github, context, pr, names) {
  const present = risks.filter(level => names.includes(humanRiskLabels[level]));
  if (!present.length) return [];
  let events = null, commits = new Set();
  try {
    events = await github.paginate(github.rest.issues.listEvents,
      {...context.repo, issue_number: pr.number, per_page: 100});
  } catch { /* Reported as unknown. */ }
  try {
    commits = new Set((await github.paginate(github.rest.pulls.listCommits,
      {...context.repo, pull_number: pr.number, per_page: 100})).map(commit => commit.sha));
  } catch { /* Reported as unknown. */ }
  const history = [];
  for (const level of present) {
    const name = humanRiskLabels[level];
    const event = (events || []).filter(item => item.event === 'labeled' && item.label?.name === name &&
        typeof item.created_at === 'string')
      .sort((a, b) => a.created_at.localeCompare(b.created_at)).at(-1);
    let head = null;
    if (event) {
      try {
        const {data} = await github.rest.actions.listWorkflowRunsForRepo({...context.repo,
          event: 'pull_request', branch: pr.head.ref, created: `<=${event.created_at}`, per_page: 1});
        const run = data.workflow_runs[0];
        if (run && /^[0-9a-f]{40}$/.test(run.head_sha) &&
            (run.pull_requests?.some(item => item.number === pr.number) || commits.has(run.head_sha))) {
          head = run.head_sha;
        }
      } catch { /* Reported as unknown. */ }
    }
    history.push({level, name, actor: event?.actor?.login || null, at: event?.created_at || null,
      head});
  }
  return history;
}
function formatHumanLabels(history, risk, coreDevelopers, headSha) {
  if (!history.length) return '';
  const logins = coreDevelopers?.core_developers.map(person => person.login.toLowerCase());
  const lines = history.map(({name, actor, at, head}) => {
    const who = actor ? `set by ${plain(actor)}` : 'set by an unknown account';
    const when = at ? ` on ${plain(at.replace('T', ' ').replace(/Z$/, ' UTC'))}` : '';
    const commit = !at ? '' : !head ? ', at a head commit that could not be determined' :
      head === headSha ? ', at the reviewed commit' :
        `, when the head was \`${head.slice(0, 10)}\`: the PR has changed since`;
    const warning = !actor ? ' **Warning:** who set it is unknown, so it may not come from a ' +
      'core developer.' : logins && !logins.includes(actor.toLowerCase()) ?
      ` **Warning:** ${plain(actor)} is not a core developer, so the label does not meet the ` +
        'approval policy.' : '';
    return `- \`${name}\`, ${who}${when}${commit}.${warning}`;
  });
  const decides = history[history.length - 1].level;
  const below = risks.includes(risk) && risks.indexOf(decides) < risks.indexOf(risk);
  return '\n\n### Risk label set by core developers\n\n' + lines.join('\n') +
    (logins ? '' : `\n\n${coreDevelopersPath} is missing or invalid, so whether the label comes ` +
      'from a core developer cannot be checked.') +
    (below ? `\n\n**Warning:** the label that decides, \`${humanRiskLabels[decides]}\`, is below ` +
      `this report's risk, ${risk}. Check that it still holds for the reviewed commit.` : '') +
    '\n\nThe label decides the approvals; this review never changes it.';
}
async function setRiskLabels(github, context, number, risk, {failed = false, disputed = false} = {}) {
  const managed = failed ? [] : [...Object.values(riskLabels), incompleteLabel, disputedLabel];
  const wanted = failed ? [incompleteLabel] :
    [riskLabels[risk] || riskLabels.HIGH, ...(disputed ? [disputedLabel] : [])];
  const labels = await github.paginate(github.rest.issues.listLabelsOnIssue,
    {...context.repo, issue_number: number, per_page: 100});
  const names = labels.map(label => label.name);
  for (const name of names.filter(name => managed.includes(name) && !wanted.includes(name))) {
    await github.rest.issues.removeLabel({...context.repo, issue_number: number, name});
  }
  const missing = wanted.filter(name => !names.includes(name));
  if (missing.length) {
    await github.rest.issues.addLabels({...context.repo, issue_number: number, labels: missing});
  }
}

// The risks in second-review comments posted by maintainers. Others could copy
// the marker, so only these authors count. Old and new comments both carry a
// "**Risk: X**" line.
const secondMarker = '<!-- solids4foam-ai-review-second -->';
const maintainerAssociations = ['OWNER', 'MEMBER', 'COLLABORATOR'];
// With `sha`, only reviews of that commit count: a review of an earlier
// commit is historical and cannot dispute the current report.
function secondReviewRisks(comments, sha = null) {
  return comments.filter(c => maintainerAssociations.includes(c.author_association) &&
    c.body?.startsWith(secondMarker) &&
    (sha === null || c.body.match(/^Reviewed commit: `([0-9a-f]{40})`$/m)?.[1] === sha))
    .map(c => c.body.match(/^\*\*Risk: (LOW|MEDIUM|HIGH)\*\*/m)?.[1])
    .filter(Boolean);
}
// Disputed: any second review differs from this report by a level or more.
function isDisputed(own, seconds) {
  return risks.includes(own) && seconds.some(risk => risk !== own);
}
function formatCoverage(coverage, max = Infinity, listed = Infinity) {
  const omitted = coverage.omitted.slice(0, listed);
  const more = coverage.omitted.length - omitted.length;
  const allFull = Array.isArray(coverage.full_files) ? coverage.full_files : [];
  const full = allFull.slice(0, listed);
  return `**Patch coverage: ${coverage.status.toUpperCase()}** ` +
    (allFull.length ?
      `(supplied hunks, plus the full post-change text of ${allFull.length} ` +
        `file${allFull.length === 1 ? '' : 's'} as context; other source and linked evidence ` +
        'are not inspected).\n\n' :
      '(supplied hunks only; surrounding source and linked evidence are not inspected).\n\n') +
    (full.length ? 'Seen in full:\n' + full.map(path => `- ${plain(path, max)}`).join('\n') +
      (allFull.length > full.length ? `\n- and ${allFull.length - full.length} more files` : '') +
      '\n\n' : '') +
    (omitted.length ? 'Not reviewed:\n' + omitted.map(item =>
      `- ${plain(item.path, max)} (${item.reason === 'no_patch' ? 'no patch available' : 'prompt budget'})`)
      .join('\n') + (more ? `\n- and ${more} more files` : '') + '\n\n' +
      (unreviewedCode(coverage) ?
        '_The risk is at least MEDIUM: files that are not documentation or tutorial data ' +
          'were not reviewed, and the components below do not cover them._\n\n' :
        '_The files not reviewed are documentation or tutorial data, so they do not raise ' +
          'the risk._\n\n') : '');
}

// GitHub rejects comments over 65,536 characters, and escaping can expand
// model text up to five times. Rather than discard a valid report, shorten
// each text field (and the path lists) step by step until it fits. The last
// step fits any schema-valid report: 66 model fields and 15 check locations
// of 61 characters, escaped, plus 10 full-file and 10 not-reviewed paths, is
// under 60,000 characters (tested with the worst escaping).
const commentLimit = 60000;
const fitSteps = [[Infinity, Infinity], [1000, 100], [500, 50], [250, 30], [120, 20], [60, 10]];
function fitComment(render) {
  for (const [max, listed] of fitSteps) {
    const body = render(max, listed);
    if (body.length <= commentLimit) return body;
  }
  throw new Error('Report too large');
}

// The agent skill shared by all solids4foam agents, read from the trusted base
// branch on every run (never copied), so the reviewer knows the same rules.
// `read` defaults to the trusted checkout; the local second review passes a
// reader that fetches the same files from the PR's base branch on GitHub.
const skillPath = '.agents/skills/solids4foam/SKILL.md';
const readCheckout = path => fs.readFileSync(path, 'utf8');
function repositoryGuide(read = readCheckout) {
  const skill = read(skillPath).replace(/^---\n[\s\S]*?\n---\n+/, '');
  const release = read('CHANGELOG.md').match(/^## \[(v[^\]]+)\]/m);
  return `## Repository guide (trusted, from \`${skillPath}\` on the base branch)\n\n` +
    (release ? `Latest released version in CHANGELOG.md: ${release[1]}\n\n` : '') +
    skill.trim();
}

// Budget the JSON-escaped *whole prompt*. 600 KB is about 250k tokens (about
// USD 1 of Opus 5.5 input), enough for whole patches of large refactoring PRs.
// The prompt reaches the analysis step as a file, never as a step output.
const promptBudget = 600000;
// `fullFiles` ({path, content}, from fetchFullFiles) adds the post-change text
// of changed files after the patches, as context, only within what the patches
// leave of the budget: patches always take priority. `room` reports the bytes
// the patches left.
function buildPrompt(pr, files, read = readCheckout, fullFiles = []) {
  const instructions = read('.github/review/instructions.md');
  const guide = repositoryGuide(read);
  const selected = [], omitted = [], full = [];
  const priority = file => file.filename.startsWith('src/') ? 0 :
    file.filename.startsWith('applications/') ? 1 :
    /(^|\/)(polyMesh|0)\/|\.csv$/.test(file.filename) ? 3 : 2;
  // `system` is trusted (base branch); `data` is the untrusted PR. The Messages
  // API call sends them as the system prompt and the user message; the local
  // second review sends `prompt`, which is exactly system + blank line + data.
  const system = `${instructions}\n\n${guide}`;
  // Deterministic checks are computed from all changed files, including any
  // left out of the prompt. Only their fixed ids appear outside the untrusted
  // block; their locations (PR file paths) stay inside it.
  const triggered = triggeredChecks(files);
  const checks = triggered.map(c => ({id: c.id, locations: c.locations}));
  const data = () => `Reviewed head: ${pr.head.sha}\nBase: ${pr.base.sha}\n` +
    `Deterministic checks triggered by the diff: ${triggered.map(c => c.id).join(', ') || 'none'}\n` +
    `\nUNTRUSTED PR DATA (JSON):\n${JSON.stringify({title: pr.title, body: pr.body,
      deterministic_checks: checks, files: selected, not_reviewed: omitted, full_files: full})}`;
  const prompt = () => `${system}\n\n${data()}`;
  // Reserve manifest space before selecting any patches; never silently truncate a patch.
  // The limit covers instructions and guide (~27 KB escaped) plus the file manifest.
  for (const file of files) omitted.push({path: file.filename,
    reason: file.patch ? 'budget' : 'no_patch'});
  if (Buffer.byteLength(JSON.stringify(prompt())) > 45000) throw new Error('metadata_too_large');
  for (const file of files.slice().sort((a, b) => priority(a) - priority(b))) {
    if (!file.patch) continue;
    const item = {filename: file.filename, previous_filename: file.previous_filename,
      status: file.status, patch: file.patch};
    const index = omitted.findIndex(entry => entry.path === file.filename);
    const [entry] = omitted.splice(index, 1);
    selected.push(item);
    if (Buffer.byteLength(JSON.stringify(prompt())) > promptBudget) {
      selected.pop();
      omitted.push(entry);
    }
  }
  if (!selected.length) throw new Error('nothing_reviewable');
  const room = promptBudget - Buffer.byteLength(JSON.stringify(prompt()));
  // Context only for files whose patch is in the prompt, and for the unchanged
  // header of a reviewed .C file.
  const reviewed = new Set(selected.map(item => item.filename));
  const listed = new Set(files.map(file => file.filename));
  for (const item of selected) {
    const header = matchingHeader(item.filename);
    if (item.status !== 'removed' && header && !listed.has(header)) reviewed.add(header);
  }
  for (const file of fullFiles) {
    if (!reviewed.has(file.path) || full.some(item => item.path === file.path)) continue;
    full.push({path: file.path, ref: pr.head.sha, content: file.content});
    if (Buffer.byteLength(JSON.stringify(prompt())) > promptBudget) full.pop();
  }
  const left = new Set(omitted.map(entry => entry.path));
  return {prompt: prompt(), system, data: data(), room, triggered,
    coverage: {status: omitted.length ? 'partial' : 'complete', omitted,
      unreviewed_code: omitsCode(files.filter(file => left.has(file.filename))
        .flatMap(file => [file.filename, file.previous_filename].filter(Boolean))),
      full_files: full.map(item => item.path)}};
}

// Full post-change text of changed files (#729), so the reviewer sees the
// rest of a half-edited function, the matching header and nearby callers.
// Fetched at the PR head SHA through the contents API, as data: PR code is
// never checked out or run. Only modified or renamed files with a reviewed
// patch qualify: an added file's patch already is the whole file, and
// deletions have no post-change text. C/C++ in src/ and applications/ come
// first, then other C/C++ and Make lists, then other text; a class's changed
// .C and .H stay adjacent. The unchanged .H of a changed .C is included too:
// its declarations, member data and virtual signatures are often what is
// needed to judge the .C change. It follows the changed files of its group, so
// it never displaces one of them under the cap or the budget, but comes before
// the next group. Tutorial mesh/field/CSV data and binaries are skipped, as
// is CHANGELOG.md: about 80 KB, touched by most PRs, and its patch says enough.
// At most maxFullFiles requests per run, well within the Actions token's
// 1000 requests per hour.
const maxFullFiles = 40;
const maxFullFileBytes = 1000000;
const dataFile = /(^|\/)(polyMesh|0|0\.orig)\/|\.(csv|dat|xy|vtk|vtu|vtp|stl|obj|msh|gz|tgz|xz|zip|png|jpe?g|gif|svg|pdf|eps)$/i;
function fullFilePriority(path) {
  if (dataFile.test(path) || path === 'CHANGELOG.md') return null;
  if (/^(src|applications)\//.test(path) && cxxFile.test(path)) return 0;
  return cxxFile.test(path) || /(^|\/)Make\/(files|options)[^/]*$/.test(path) ? 1 : 2;
}
const matchingHeader = path => path.endsWith('.C') ? `${path.slice(0, -2)}.H` : null;
function fullFileCandidates(files, omitted = []) {
  const skip = new Set(omitted.map(item => item.path));
  const listed = new Set(files.map(file => file.filename));
  const stem = path => path.replace(/\.[^./]*$/, '');
  const changed = files.filter(file => file.patch && ['modified', 'renamed', 'changed'].includes(file.status) &&
      !skip.has(file.filename) && fullFilePriority(file.filename) !== null)
    .map(file => file.filename);
  // Headers not in the PR file list are unchanged; fetching a path that does
  // not exist only leaves it out.
  const headers = files.filter(file => file.patch && file.status !== 'removed' &&
      !skip.has(file.filename) && fullFilePriority(file.filename) !== null)
    .map(file => matchingHeader(file.filename))
    .filter(header => header && !listed.has(header));
  const unchanged = new Set(headers);
  return [...changed, ...unchanged]
    .sort((a, b) => fullFilePriority(a) - fullFilePriority(b) ||
      unchanged.has(a) - unchanged.has(b) ||
      stem(a).localeCompare(stem(b)) || a.localeCompare(b))
    .slice(0, maxFullFiles);
}
// Each line starts with its number and `|`, so findings can cite exact lines.
function numberLines(text) {
  const lines = text.split('\n');
  if (lines.length > 1 && lines[lines.length - 1] === '') lines.pop();
  return lines.map((line, i) => `${i + 1}|${line}`).join('\n');
}
// The text of a contents-API response, or null unless it is a regular UTF-8
// file under 1 MB (the API sends no content for larger files).
function fileText(data) {
  if (data?.type !== 'file' || data.encoding !== 'base64' || typeof data.content !== 'string' ||
      !Number.isSafeInteger(data.size) || data.size >= maxFullFileBytes) return null;
  const bytes = Buffer.from(data.content, 'base64');
  if (bytes.length !== data.size || bytes.includes(0)) return null;
  try {
    return new TextDecoder('utf-8', {fatal: true}).decode(bytes);
  } catch {
    return null;
  }
}
// Bytes a full file adds to the prompt as buildPrompt measures it: its entry
// is JSON-encoded in the PR data, and escaped again when the whole prompt is
// measured, which for source is 5-15% more than the text itself. `ref` is the
// 40-character head SHA; the -1 drops the outer quotes and adds the comma.
function fullFileBytes(path, content) {
  const entry = JSON.stringify({path, ref: '0'.repeat(40), content});
  return Buffer.byteLength(JSON.stringify(entry)) - 1;
}
// Fetches candidates in order while their size in the prompt fits in `room`,
// so buildPrompt keeps every fetched file; a file that cannot be fetched or
// decoded is left out, never failing the review.
async function fetchFullFiles(paths, getFile, room) {
  const out = [];
  let used = 0;
  for (const path of paths) {
    if (room - used < 1000) break;
    let text = null;
    try { text = fileText(await getFile(path)); } catch { /* Left out. */ }
    if (text === null) continue;
    const content = numberLines(text);
    const bytes = fullFileBytes(path, content);
    if (used + bytes > room) continue;
    used += bytes;
    out.push({path, content});
  }
  return out;
}
// buildPrompt plus the full files. `getFile(path)` returns the contents-API
// response for `path` at the PR head SHA. CI and the second review share it.
async function buildReviewPrompt(pr, files, getFile, read = readCheckout) {
  const cache = new Map();
  const cached = path => {
    if (!cache.has(path)) cache.set(path, read(path));
    return cache.get(path);
  };
  const patchOnly = buildPrompt(pr, files, cached);
  const full = await fetchFullFiles(fullFileCandidates(files, patchOnly.coverage.omitted),
    getFile, patchOnly.room);
  return full.length ? buildPrompt(pr, files, cached, full) : patchOnly;
}
async function prepare({github, context, core}, env = process.env) {
  fs.rmSync(inputFile(env), {force: true});
  try {
    const pr = context.payload.pull_request;
    const args = {...context.repo, pull_number: pr.number};
    const {data: current} = await github.rest.pulls.get(args);
    if (current.head.sha !== pr.head.sha || current.state !== 'open' || current.draft) {
      throw new Error('pr_changed_or_ineligible');
    }
    const files = await github.paginate(github.rest.pulls.listFiles, {...args, per_page: 100});
    if (!files.length || files.length >= 3000) throw new Error('file_list_incomplete');
    const getFile = path => github.rest.repos.getContent({...context.repo, path,
      ref: current.head.sha}).then(response => response.data);
    const result = await buildReviewPrompt(current, files, getFile);
    const {data: after} = await github.rest.pulls.get(args);
    if (after.head.sha !== pr.head.sha || after.base.sha !== current.base.sha) {
      throw new Error('pr_changed_during_collection');
    }
    // Passed to the analysis step as a file, never as environment variables
    // (which Actions prints in the step log).
    fs.writeFileSync(inputFile(env), JSON.stringify({system: result.system, data: result.data}),
      {mode: 0o600});
    core.setOutput('coverage', JSON.stringify(result.coverage));
    core.setOutput('base_sha', current.base.sha);
    core.setOutput('schema', JSON.stringify(schema));
    core.setOutput('risk_floor', riskFloor(files));
  } catch (error) {
    const reasons = ['metadata_too_large', 'nothing_reviewable', 'pr_changed_or_ineligible',
      'file_list_incomplete', 'pr_changed_during_collection'];
    core.setOutput('collection_reason', reasons.includes(error.message) ? error.message : 'collection_failed');
    throw new Error('PR evidence collection failed; see the machine-readable collection reason.');
  }
}
// `read` defaults to the trusted base-branch checkout of the publish job.
async function publish({github, context, core}, env = process.env, read = readCheckout) {
  const pr = context.payload.pull_request;
  const args = {...context.repo, pull_number: pr.number};
  const {data: current} = await github.rest.pulls.get(args);
  if (current.head.sha !== pr.head.sha || current.state !== 'open' || current.draft ||
      (env.REVIEW_BASE_SHA && current.base.sha !== env.REVIEW_BASE_SHA)) {
    core.notice('No report published: the PR changed or is no longer eligible.');
    return {status: 'skipped'};
  }
  // Only fixed codes and validated identifiers cross from the analysis job.
  let analysis = {};
  try { analysis = JSON.parse(env.REVIEW_TELEMETRY || '{}') || {}; } catch { /* No signal. */ }
  const served = /^[a-z0-9.-]{1,64}$/.test(analysis.served_model || '') ? analysis.served_model : null;
  const run = `${context.serverUrl}/${context.repo.owner}/${context.repo.repo}/actions/runs/${context.runId}`;
  const heading = `## Claude advisory review\n\nReviewed commit: \`${pr.head.sha}\`\n\n` +
    '**Applies only if this SHA matches the current PR head.**\n\n' +
    `[Workflow run](${run}) · Attempt ${env.GITHUB_RUN_ATTEMPT || '1'}\n\n` +
    `Requested API model: ${plain(env.CLAUDE_REVIEW_MODEL || 'unspecified')}; ` +
    `effort: ${plain(env.CLAUDE_REVIEW_EFFORT || 'unspecified')}.` +
    (served && served !== env.CLAUDE_REVIEW_MODEL ?
      ` **Served by fallback model ${plain(served)}** after a safety decline.` : '') + '\n\n';
  const guide = `${context.serverUrl}/${context.repo.owner}/${context.repo.repo}` +
    '/blob/development/CONTRIBUTING.md#reviewing-pull-requests';
  // One sticky conversation comment, never an approval or merge API call.
  const marker = '<!-- solids4foam-ai-review -->';
  const comments = await github.paginate(github.rest.issues.listComments,
    {...context.repo, issue_number: pr.number, per_page: 100});
  const seconds = secondReviewRisks(comments, pr.head.sha);
  const coreDevelopers = readCoreDevelopers(read);
  if (!coreDevelopers) core.warning(`${coreDevelopersPath} is missing or invalid; the report ` +
    'states only the general approval policy.');
  const requirement = approvalRequirement(coreDevelopers, pr.user?.login);
  // A failure to read the label history must not hide the report.
  let history = [];
  try {
    history = await humanLabelHistory(github, context, pr,
      (current.labels || []).map(label => label.name));
  } catch {
    core.warning('Could not read the history of the risk labels.');
  }
  const humanLabels = own => formatHumanLabels(history, own, coreDevelopers, pr.head.sha);
  let body, coverage, risk = null;
  let failed = false;
  try {
    if (env.REVIEW_RESULT !== 'success' || env.CLAUDE_CONCLUSION !== 'success') throw new Error('execution_failed');
    const data = validate(env.REVIEW_JSON);
    coverage = JSON.parse(env.REVIEW_COVERAGE);
    if (!['complete', 'partial'].includes(coverage.status) || !Array.isArray(coverage.omitted) ||
        (coverage.full_files !== undefined && (!Array.isArray(coverage.full_files) ||
          coverage.full_files.some(path => typeof path !== 'string'))) ||
        (coverage.unreviewed_code !== undefined && typeof coverage.unreviewed_code !== 'boolean') ||
        Buffer.byteLength(env.REVIEW_COVERAGE) > 30000) throw new Error('Invalid coverage');
    // The deterministic checks, recomputed from the same head SHA's file list
    // (checked above), so the workflow file on master needs no new output.
    // A failure here must not discard a valid report: the checklist says so.
    let triggered = null;
    try {
      triggered = triggeredChecks(await github.paginate(github.rest.pulls.listFiles,
        {...args, per_page: 100}));
    } catch { /* Reported in the checklist. */ }
    const floor = reportFloor(env.RISK_FLOOR, coverage);
    risk = reportRisk(data, floor);
    body = fitComment((max, listed) => heading + formatCoverage(coverage, max, listed) +
      formatAssessment(data, floor, triggered, max) + humanLabels(risk) +
      reviewProcessNotice(pr.number, guide, risk, seconds, requirement));
  } catch {
    failed = true;
    const known = ['metadata_too_large', 'nothing_reviewable', 'file_list_incomplete',
      'pr_changed_or_ineligible', 'pr_changed_during_collection', 'collection_failed'];
    const status = httpStatus(analysis.api_error_status) ? ` (HTTP ${analysis.api_error_status})` : '';
    const reason = known.includes(env.COLLECTION_REASON) ? env.COLLECTION_REASON :
      analysisReasons.includes(analysis.failure_reason) ? `analysis_${analysis.failure_reason}${status}` :
        'execution_or_report_failed';
    body = heading + '**Status: INCOMPLETE — no successful AI review.**\n\n' +
      '**Risk: not assessed.** Any `ai-risk` label on this PR is from an earlier commit.\n\n' +
      `Reason: ${reason}. Human review is required. See the workflow run for details.` +
      humanLabels(null) + reviewProcessNotice(pr.number, guide, null, seconds, requirement);
  }
  const previous = comments.find(comment => comment.user?.login === 'github-actions[bot]' &&
    comment.body?.startsWith(marker));
  body = `${marker}\n${body}`;
  if (previous) await github.rest.issues.updateComment({...context.repo, comment_id: previous.id, body});
  else await github.rest.issues.createComment({...context.repo, issue_number: pr.number, body});
  // The comment is the record; a label failure is reported but does not hide it.
  try {
    await setRiskLabels(github, context, pr.number, risk,
      {failed, disputed: !failed && isDisputed(risk, seconds)});
  } catch {
    core.warning('Could not update the ai-risk labels; the review comment is authoritative.');
  }
  if (failed) core.setFailed('AI review incomplete; failure report published.');
  return {status: failed ? 'failed' : 'completed', coverage: failed ? 'incomplete' : coverage.status};
}
module.exports = {promptBudget, maxFullFiles, maxFullFileBytes, fullFileCandidates, fileText,
  numberLines, fetchFullFiles, buildReviewPrompt, riskLabels, incompleteLabel,
  disputedLabel, humanRiskLabels, humanLabelHistory, formatHumanLabels, setRiskLabels, secondMarker, secondReviewRisks, isDisputed, risks, schema, apiSchema, analyse,
  inputFile, replayContent, addUsage, retryDelay, clientOptions, maxRequests, analysisReasons,
  httpStatus, limits, maxReportChars, maxReportBytes, commentLimit, fitComment, validate,
  classifyRisk, componentRisk, reportRisk, pathRisk, referenceRisk, riskFloor, coverageRisk, reportFloor,
  changedLines,
  triggeredChecks, domainChecks, keptCheck, checkRoute, formatChecklist, buildPrompt, formatAssessment,
  formatCoverage, reviewProcessNotice, plain, prepare, publish, coreDevelopersPath,
  maxCoreDevelopers, parseCoreDevelopers, readCoreDevelopers, approvalPolicy, approvalRequirement,
  formatRequirement};
