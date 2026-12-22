/**
 * Cloudflare Pages Function: /api/leaderboard
 * Backed by a free Cloudflare D1 SQLite database bound as `DB`.
 *
 * GET  /api/leaderboard?dataset=...&mode=ant|guess&daily=1|0&date=YYYY-MM-DD&limit=15
 * POST /api/leaderboard  (JSON LeaderboardEntry) -> validates, inserts, returns { ok, rank, entries }
 */

interface D1PreparedStatement {
  bind(...values: unknown[]): D1PreparedStatement;
  first<T = Record<string, unknown>>(colName?: string): Promise<T | null>;
  all<T = Record<string, unknown>>(): Promise<{ results: T[] }>;
  run(): Promise<{ success: boolean; meta?: { last_row_id?: number } }>;
}

interface D1Database {
  prepare(query: string): D1PreparedStatement;
  exec(query: string): Promise<unknown>;
}

interface Env {
  DB?: D1Database;
}

interface PagesContext {
  request: Request;
  env: Env;
}

interface DbRow {
  id: number;
  player: string;
  score: number;
  elapsed_seconds: number;
  wrong_turns: number;
  hints_used: number;
  mode: 'ant' | 'guess';
  dataset_key: string;
  date_key: string;
  is_daily: number;
  target_name: string;
  created_at: number;
}

const JSON_HEADERS: Record<string, string> = {
  'content-type': 'application/json; charset=utf-8',
  'cache-control': 'no-store',
};

let schemaInitialized = false;

async function ensureSchema(db: D1Database): Promise<void> {
  if (schemaInitialized) return;
  await db
    .prepare(
      `CREATE TABLE IF NOT EXISTS leaderboard_entries (
        id INTEGER PRIMARY KEY AUTOINCREMENT,
        player TEXT NOT NULL,
        score INTEGER NOT NULL,
        elapsed_seconds REAL NOT NULL,
        wrong_turns INTEGER NOT NULL DEFAULT 0,
        hints_used INTEGER NOT NULL DEFAULT 0,
        mode TEXT NOT NULL CHECK (mode IN ('ant', 'guess')),
        dataset_key TEXT NOT NULL,
        date_key TEXT NOT NULL,
        is_daily INTEGER NOT NULL DEFAULT 0,
        target_name TEXT NOT NULL DEFAULT '',
        created_at INTEGER NOT NULL
      )`,
    )
    .run();
  await db
    .prepare(
      `CREATE INDEX IF NOT EXISTS idx_lb_query
       ON leaderboard_entries (dataset_key, mode, is_daily, date_key, score DESC, elapsed_seconds ASC)`,
    )
    .run();
  schemaInitialized = true;
}

function toClientEntry(row: DbRow) {
  return {
    id: row.id,
    player: row.player,
    score: row.score,
    elapsedSeconds: row.elapsed_seconds,
    wrongTurns: row.wrong_turns,
    hintsUsed: row.hints_used,
    mode: row.mode,
    datasetKey: row.dataset_key,
    dateKey: row.date_key,
    isDaily: row.is_daily === 1,
    targetName: row.target_name,
    timestamp: row.created_at,
  };
}

function sanitizePlayer(raw: unknown): string {
  const s = typeof raw === 'string' ? raw : '';
  const cleaned = s.replace(/[\u0000-\u001f\u007f<>]/g, '').trim().slice(0, 14);
  return cleaned || 'ANT';
}

function isValidDateKey(s: string): boolean {
  return /^\d{4}-\d{2}-\d{2}$/.test(s);
}

async function queryEntries(
  db: D1Database,
  datasetKey: string,
  mode: 'ant' | 'guess' | null,
  isDaily: boolean,
  dateKey: string | null,
  limit: number,
) {
  if (isDaily && dateKey) {
    if (mode) {
      const res = await db
        .prepare(
          `SELECT id, player, score, elapsed_seconds, wrong_turns, hints_used,
                  mode, dataset_key, date_key, is_daily, target_name, created_at
           FROM leaderboard_entries
           WHERE dataset_key = ? AND mode = ? AND is_daily = 1 AND date_key = ?
           ORDER BY score DESC, elapsed_seconds ASC, id ASC
           LIMIT ?`,
        )
        .bind(datasetKey, mode, dateKey, limit)
        .all<DbRow>();
      return res.results.map(toClientEntry);
    }
    const res = await db
      .prepare(
        `SELECT id, player, score, elapsed_seconds, wrong_turns, hints_used,
                mode, dataset_key, date_key, is_daily, target_name, created_at
         FROM leaderboard_entries
         WHERE dataset_key = ? AND is_daily = 1 AND date_key = ?
         ORDER BY score DESC, elapsed_seconds ASC, id ASC
         LIMIT ?`,
      )
      .bind(datasetKey, dateKey, limit)
      .all<DbRow>();
    return res.results.map(toClientEntry);
  }

  if (mode) {
    const res = await db
      .prepare(
        `SELECT id, player, score, elapsed_seconds, wrong_turns, hints_used,
                mode, dataset_key, date_key, is_daily, target_name, created_at
         FROM leaderboard_entries
         WHERE dataset_key = ? AND mode = ?
         ORDER BY score DESC, elapsed_seconds ASC, id ASC
         LIMIT ?`,
      )
      .bind(datasetKey, mode, limit)
      .all<DbRow>();
    return res.results.map(toClientEntry);
  }

  const res = await db
    .prepare(
      `SELECT id, player, score, elapsed_seconds, wrong_turns, hints_used,
              mode, dataset_key, date_key, is_daily, target_name, created_at
       FROM leaderboard_entries
       WHERE dataset_key = ?
       ORDER BY score DESC, elapsed_seconds ASC, id ASC
       LIMIT ?`,
    )
    .bind(datasetKey, limit)
    .all<DbRow>();
  return res.results.map(toClientEntry);
}

export async function onRequestGet(context: PagesContext): Promise<Response> {
  const { env, request } = context;
  if (!env.DB) {
    return new Response(
      JSON.stringify({ configured: false, error: 'D1 database binding "DB" not configured', entries: [] }),
      { status: 503, headers: JSON_HEADERS },
    );
  }

  try {
    await ensureSchema(env.DB);
    const url = new URL(request.url);
    const datasetKey = (url.searchParams.get('dataset') || '').trim().slice(0, 120);
    if (!datasetKey) {
      return new Response(JSON.stringify({ error: 'Missing dataset parameter' }), {
        status: 400,
        headers: JSON_HEADERS,
      });
    }

    const modeParam = url.searchParams.get('mode');
    const mode = modeParam === 'ant' || modeParam === 'guess' ? modeParam : null;
    const isDaily = url.searchParams.get('daily') === '1';
    const dateParam = (url.searchParams.get('date') || '').trim();
    const dateKey = isValidDateKey(dateParam) ? dateParam : null;
    const limitRaw = Number.parseInt(url.searchParams.get('limit') || '15', 10);
    const limit = Number.isFinite(limitRaw) ? Math.max(1, Math.min(30, limitRaw)) : 15;

    const entries = await queryEntries(env.DB, datasetKey, mode, isDaily, dateKey, limit);
    return new Response(JSON.stringify({ configured: true, entries }), {
      status: 200,
      headers: JSON_HEADERS,
    });
  } catch (err) {
    return new Response(
      JSON.stringify({ configured: false, error: err instanceof Error ? err.message : 'Database error' }),
      { status: 500, headers: JSON_HEADERS },
    );
  }
}

export async function onRequestPost(context: PagesContext): Promise<Response> {
  const { env, request } = context;
  if (!env.DB) {
    return new Response(
      JSON.stringify({ configured: false, error: 'D1 database binding "DB" not configured' }),
      { status: 503, headers: JSON_HEADERS },
    );
  }

  try {
    await ensureSchema(env.DB);
    const body = (await request.json()) as Record<string, unknown>;

    const player = sanitizePlayer(body.player);
    const mode = body.mode === 'guess' ? 'guess' : body.mode === 'ant' ? 'ant' : null;
    const datasetKey =
      typeof body.datasetKey === 'string' ? body.datasetKey.trim().slice(0, 120) : '';
    const dateKey =
      typeof body.dateKey === 'string' && isValidDateKey(body.dateKey.trim())
        ? body.dateKey.trim()
        : new Date().toISOString().slice(0, 10);
    const isDaily = Boolean(body.isDaily);
    const targetName =
      typeof body.targetName === 'string' ? body.targetName.trim().slice(0, 120) : '';

    const rawScore = Number(body.score);
    const rawElapsed = Number(body.elapsedSeconds);
    const rawWrong = Number(body.wrongTurns ?? 0);
    const rawHints = Number(body.hintsUsed ?? 0);

    if (!mode || !datasetKey || !Number.isFinite(rawScore) || !Number.isFinite(rawElapsed)) {
      return new Response(JSON.stringify({ error: 'Invalid leaderboard payload' }), {
        status: 400,
        headers: JSON_HEADERS,
      });
    }

    // Sanity bounds to prevent tampered scores
    const score = Math.max(0, Math.min(2500, Math.round(rawScore)));
    const elapsedSeconds = Math.max(0.5, Math.min(86400, Math.round(rawElapsed * 10) / 10));
    const wrongTurns = Number.isFinite(rawWrong) ? Math.max(0, Math.min(500, Math.round(rawWrong))) : 0;
    const hintsUsed = Number.isFinite(rawHints) ? Math.max(0, Math.min(100, Math.round(rawHints))) : 0;
    const createdAt = Date.now();

    const insertRes = await env.DB.prepare(
      `INSERT INTO leaderboard_entries
        (player, score, elapsed_seconds, wrong_turns, hints_used, mode, dataset_key, date_key, is_daily, target_name, created_at)
       VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)`,
    )
      .bind(
        player,
        score,
        elapsedSeconds,
        wrongTurns,
        hintsUsed,
        mode,
        datasetKey,
        dateKey,
        isDaily ? 1 : 0,
        targetName,
        createdAt,
      )
      .run();

    const insertedId = insertRes.meta?.last_row_id ?? null;

    // Compute exact global rank for this submission
    let rankRow: { ahead: number } | null;
    if (isDaily) {
      rankRow = await env.DB.prepare(
        `SELECT COUNT(*) AS ahead FROM leaderboard_entries
         WHERE dataset_key = ? AND mode = ? AND is_daily = 1 AND date_key = ?
           AND (score > ? OR (score = ? AND elapsed_seconds < ?))`,
      )
        .bind(datasetKey, mode, dateKey, score, score, elapsedSeconds)
        .first<{ ahead: number }>();
    } else {
      rankRow = await env.DB.prepare(
        `SELECT COUNT(*) AS ahead FROM leaderboard_entries
         WHERE dataset_key = ? AND mode = ?
           AND (score > ? OR (score = ? AND elapsed_seconds < ?))`,
      )
        .bind(datasetKey, mode, score, score, elapsedSeconds)
        .first<{ ahead: number }>();
    }
    const rank = (rankRow?.ahead ?? 0) + 1;

    const entries = await queryEntries(env.DB, datasetKey, mode, isDaily, isDaily ? dateKey : null, 15);
    return new Response(JSON.stringify({ ok: true, id: insertedId, rank, entries }), {
      status: 201,
      headers: JSON_HEADERS,
    });
  } catch (err) {
    return new Response(
      JSON.stringify({ ok: false, error: err instanceof Error ? err.message : 'Failed to save score' }),
      { status: 500, headers: JSON_HEADERS },
    );
  }
}

export async function onRequestOptions(): Promise<Response> {
  return new Response(null, { status: 204, headers: JSON_HEADERS });
}
