-- Cloudflare D1 schema for PhyloTree 3D Global Leaderboard
CREATE TABLE IF NOT EXISTS leaderboard_entries (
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
);

CREATE INDEX IF NOT EXISTS idx_lb_query
  ON leaderboard_entries (dataset_key, mode, is_daily, date_key, score DESC, elapsed_seconds ASC);
