/**
 * Cloudflare Pages Function: /api/ghost
 * Stores & retrieves Ghost Ant Race runs in the existing Cloudflare D1 database (`DB`)
 * so Ghost Race share links stay short (~50 chars: `/?ghostId=a8k2m9p4`) instead of
 * multi-thousand-character base64 URLs that get truncated by messaging apps!
 */

interface D1PreparedStatement {
  bind(...values: unknown[]): D1PreparedStatement;
  first<T = Record<string, unknown>>(colName?: string): Promise<T | null>;
  run(): Promise<{ success: boolean }>;
}

interface D1Database {
  prepare(query: string): D1PreparedStatement;
}

interface Env {
  DB?: D1Database;
}

interface PagesContext {
  request: Request;
  env: Env;
}

const JSON_HEADERS: Record<string, string> = {
  'content-type': 'application/json; charset=utf-8',
  'cache-control': 'no-store',
};

let ghostSchemaReady = false;

async function ensureGhostSchema(db: D1Database): Promise<void> {
  if (ghostSchemaReady) return;
  await db
    .prepare(
      `CREATE TABLE IF NOT EXISTS ghost_runs (
        id TEXT PRIMARY KEY,
        payload TEXT NOT NULL,
        created_at INTEGER NOT NULL
      )`,
    )
    .run();
  ghostSchemaReady = true;
}

function generateShortId(length = 8): string {
  const alphabet = 'abcdefghjkmnpqrstuvwxyz23456789';
  const bytes = new Uint8Array(length);
  crypto.getRandomValues(bytes);
  let out = '';
  for (let i = 0; i < length; i++) {
    out += alphabet[bytes[i] % alphabet.length];
  }
  return out;
}

export async function onRequestGet(context: PagesContext): Promise<Response> {
  const { env, request } = context;
  if (!env.DB) {
    return new Response(JSON.stringify({ ok: false, error: 'DB not configured' }), {
      status: 503,
      headers: JSON_HEADERS,
    });
  }

  try {
    await ensureGhostSchema(env.DB);
    const url = new URL(request.url);
    const id = (url.searchParams.get('id') || '').trim();
    if (!/^[a-z0-9]{6,16}$/i.test(id)) {
      return new Response(JSON.stringify({ ok: false, error: 'Invalid ghost id' }), {
        status: 400,
        headers: JSON_HEADERS,
      });
    }

    const row = await env.DB.prepare('SELECT payload FROM ghost_runs WHERE id = ?')
      .bind(id)
      .first<{ payload: string }>();

    if (!row) {
      return new Response(JSON.stringify({ ok: false, error: 'Ghost run not found' }), {
        status: 404,
        headers: JSON_HEADERS,
      });
    }

    return new Response(JSON.stringify({ ok: true, payload: JSON.parse(row.payload) }), {
      status: 200,
      headers: JSON_HEADERS,
    });
  } catch (err) {
    return new Response(
      JSON.stringify({ ok: false, error: err instanceof Error ? err.message : 'Failed to load ghost run' }),
      { status: 500, headers: JSON_HEADERS },
    );
  }
}

export async function onRequestPost(context: PagesContext): Promise<Response> {
  const { env, request } = context;
  if (!env.DB) {
    return new Response(JSON.stringify({ ok: false, error: 'DB not configured' }), {
      status: 503,
      headers: JSON_HEADERS,
    });
  }

  try {
    await ensureGhostSchema(env.DB);
    const body = (await request.json()) as Record<string, unknown>;
    if (body.v !== 1 || typeof body.t !== 'string' || !Array.isArray(body.f) || body.f.length < 2) {
      return new Response(JSON.stringify({ ok: false, error: 'Invalid ghost payload' }), {
        status: 400,
        headers: JSON_HEADERS,
      });
    }

    // Cap serialized payload size to 32 KB for safety
    const serialized = JSON.stringify(body);
    if (serialized.length > 32_768) {
      return new Response(JSON.stringify({ ok: false, error: 'Ghost payload too large' }), {
        status: 413,
        headers: JSON_HEADERS,
      });
    }

    const id = generateShortId(8);
    await env.DB.prepare('INSERT INTO ghost_runs (id, payload, created_at) VALUES (?, ?, ?)')
      .bind(id, serialized, Date.now())
      .run();

    return new Response(JSON.stringify({ ok: true, id }), {
      status: 201,
      headers: JSON_HEADERS,
    });
  } catch (err) {
    return new Response(
      JSON.stringify({ ok: false, error: err instanceof Error ? err.message : 'Failed to save ghost run' }),
      { status: 500, headers: JSON_HEADERS },
    );
  }
}

export async function onRequestOptions(): Promise<Response> {
  return new Response(null, { status: 204, headers: JSON_HEADERS });
}
