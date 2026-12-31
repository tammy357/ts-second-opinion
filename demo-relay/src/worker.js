// Shared demo relay for the planner page. It keeps the API key on the server and limits who can spend it.
// Visitors send only the conversation; the model, the rules and the tools are fixed in pinned.json.
import { DurableObject } from 'cloudflare:workers';
import PINNED from './pinned.json';

const MAX_BODY = 60_000, MAX_MESSAGES = 24, MAX_QUESTION = 600;
const BLOCKS = { user: ['tool_result'], assistant: ['text', 'thinking', 'redacted_thinking', 'tool_use'] };

// One counter for everyone, so the daily totals are exact.
export class Counter extends DurableObject {
  async take(visitor, perVisitor, total) {
    const day = new Date().toISOString().slice(0, 10), s = this.ctx.storage;
    if (await s.get('day') !== day) { await s.deleteAll(); await s.put('day', day); }
    const all = (await s.get('all')) || 0, mine = (await s.get('v:' + visitor)) || 0;
    if (all >= total) return 'total';
    if (mine >= perVisitor) return 'visitor';
    await s.put({ all: all + 1, ['v:' + visitor]: mine + 1 });
    return 'ok';
  }
}

export function problem(messages) {
  if (!Array.isArray(messages) || !messages.length || messages.length > MAX_MESSAGES) return 'This chat is too long for the shared demo. Reload the page to start again.';
  for (let i = 0; i < messages.length; i++) {
    const m = messages[i], role = i % 2 ? 'assistant' : 'user';
    if (!m || m.role !== role || Object.keys(m).some(k => k !== 'role' && k !== 'content')) return 'Unexpected message format.';
    if (typeof m.content === 'string') { if (role === 'user' && m.content.length > MAX_QUESTION) return `Please keep questions under ${MAX_QUESTION} characters in the shared demo.`; continue; }
    if (!Array.isArray(m.content) || !m.content.length || m.content.some(b => !b || !BLOCKS[role].includes(b.type))) return 'Unexpected message format.';
  }
  return messages[messages.length - 1].role === 'user' ? null : 'Unexpected message format.';
}

async function anonymous(ip, salt) {          // the address itself is never stored
  const h = await crypto.subtle.digest('SHA-256', new TextEncoder().encode(salt + new Date().toISOString().slice(0, 10) + ip));
  return [...new Uint8Array(h)].slice(0, 12).map(b => b.toString(16).padStart(2, '0')).join('');
}

export default {
  async fetch(request, env) {
    const origin = request.headers.get('origin') || '', allowed = origin === env.ALLOWED_ORIGIN;
    const headers = { 'content-type': 'application/json', 'cache-control': 'no-store', vary: 'origin',
      ...(allowed && { 'access-control-allow-origin': origin, 'access-control-allow-methods': 'POST', 'access-control-allow-headers': 'content-type' }) };
    const no = (status, message) => new Response(JSON.stringify({ type: 'error', error: { type: 'demo_relay', message } }), { status, headers });
    if (!allowed) return no(403, 'This relay only serves the TS Second Opinion page.');
    if (request.method === 'OPTIONS') return new Response(null, { status: 204, headers });
    if (request.method !== 'POST') return no(405, 'Use POST.');
    if (env.DEMO_ON !== 'yes' || new Date().toISOString().slice(0, 10) > env.LAST_DAY) return no(403, 'The shared demo has ended. You can still paste your own API key');
    const text = await request.text();
    if (text.length > MAX_BODY) return no(413, 'This chat is too long for the shared demo. Reload the page to start again.');
    let messages;
    try { messages = JSON.parse(text).messages; } catch { return no(400, 'Unexpected message format.'); }
    const bad = problem(messages);
    if (bad) return no(400, bad);
    const visitor = await anonymous(request.headers.get('cf-connecting-ip') || 'unknown', env.ANTHROPIC_API_KEY.slice(-16));
    const turn = await env.COUNTER.get(env.COUNTER.idFromName('all')).take(visitor, +env.CALLS_PER_VISITOR, +env.CALLS_PER_DAY);
    if (turn !== 'ok') return no(429, (turn === 'visitor' ? 'You have used today\'s free questions' : 'Today\'s free questions have all been used') + '. Come back tomorrow, or paste your own API key');
    try {
      const r = await fetch(env.UPSTREAM || 'https://api.anthropic.com/v1/messages', { method: 'POST', signal: AbortSignal.timeout(120_000),
        headers: { 'x-api-key': env.ANTHROPIC_API_KEY, 'anthropic-version': '2023-06-01', 'content-type': 'application/json' },
        body: JSON.stringify({ ...PINNED, max_tokens: +env.MAX_TOKENS, messages }) });
      if (!r.ok) { console.log('upstream', r.status, (await r.text()).slice(0, 300)); return no(502, 'The shared demo is not available right now. You can paste your own API key'); }
      return new Response(r.body, { status: 200, headers });
    } catch (e) { console.log('upstream failed', String(e)); return no(502, 'The shared demo is not available right now. You can paste your own API key'); }
  },
};
