PRAGMA user_version=1;
CREATE TABLE IF NOT EXISTS models (
 model_id TEXT PRIMARY KEY, algorithm TEXT NOT NULL, metadata_json TEXT NOT NULL
);
CREATE TABLE IF NOT EXISTS genomes (genome_id TEXT PRIMARY KEY, provenance_json TEXT NOT NULL);
CREATE TABLE IF NOT EXISTS genes (
 genome_id TEXT NOT NULL REFERENCES genomes, gene_id TEXT NOT NULL CHECK(gene_id GLOB 'Zm00001eb[0-9][0-9][0-9][0-9][0-9][0-9]'),
 chromosome TEXT, start INTEGER, end INTEGER, native_gene_id TEXT, mapping_status TEXT NOT NULL,
 PRIMARY KEY(genome_id,gene_id)
) WITHOUT ROWID;
CREATE INDEX IF NOT EXISTS ix_genes_region ON genes(genome_id,chromosome,start,end,gene_id);
CREATE TABLE IF NOT EXISTS gene_aliases (
 genome_id TEXT NOT NULL, alias TEXT NOT NULL, gene_id TEXT NOT NULL,
 PRIMARY KEY(genome_id,alias,gene_id), FOREIGN KEY(genome_id,gene_id) REFERENCES genes
) WITHOUT ROWID;
CREATE TABLE IF NOT EXISTS runs (
 run_id TEXT PRIMARY KEY, function_id TEXT NOT NULL, function_name TEXT NOT NULL, function_kind TEXT NOT NULL,
 model_id TEXT NOT NULL REFERENCES models, data_version TEXT NOT NULL, genome_id TEXT NOT NULL REFERENCES genomes,
 catalog_json TEXT NOT NULL, input_json TEXT NOT NULL, row_count INTEGER NOT NULL, created_at TEXT NOT NULL
);
CREATE TABLE IF NOT EXISTS reference_genes (
 run_id TEXT NOT NULL REFERENCES runs, reference_id TEXT NOT NULL, gene_id_v5 TEXT, gene_id_v4 TEXT,
 network_covered INTEGER NOT NULL CHECK(network_covered IN (0,1)), payload TEXT NOT NULL,
 PRIMARY KEY(run_id,reference_id)
) WITHOUT ROWID;
CREATE TABLE IF NOT EXISTS candidates (
 run_id TEXT NOT NULL REFERENCES runs, gene_id TEXT NOT NULL, native_gene_id TEXT,
 score REAL, score_units INTEGER, rank_min INTEGER, rank_max INTEGER, N1 INTEGER, N2 INTEGER,
 status TEXT NOT NULL CHECK(status IN ('SCORED','ZERO_SCORE','REFERENCE','NO_NETWORK_SUPPORT','UNMAPPED','NO_REFERENCE_SUPPORT')),
 PRIMARY KEY(run_id,gene_id),
 CHECK ((score IS NULL AND rank_min IS NULL AND rank_max IS NULL AND score_units IS NULL) OR
        (score IS NOT NULL AND score_units IS NOT NULL AND rank_min>=1 AND rank_max>=rank_min)),
 CHECK ((status IN ('SCORED','ZERO_SCORE')) = (score IS NOT NULL))
) WITHOUT ROWID;
CREATE INDEX IF NOT EXISTS ix_candidates_score ON candidates(run_id,score DESC,gene_id);
CREATE INDEX IF NOT EXISTS ix_candidates_rank ON candidates(run_id,rank_min,gene_id);
CREATE INDEX IF NOT EXISTS ix_candidates_reverse ON candidates(gene_id,run_id);
CREATE INDEX IF NOT EXISTS ix_candidates_status ON candidates(run_id,status,score DESC,gene_id);
CREATE TABLE IF NOT EXISTS evidence_index (
 run_id TEXT NOT NULL REFERENCES runs, evidence_id TEXT NOT NULL, gene_id TEXT, evidence_type TEXT NOT NULL,
 source TEXT NOT NULL, locator TEXT NOT NULL, payload TEXT NOT NULL, PRIMARY KEY(run_id,evidence_id)
) WITHOUT ROWID;
CREATE INDEX IF NOT EXISTS ix_evidence_gene ON evidence_index(run_id,gene_id,evidence_id);
CREATE TABLE IF NOT EXISTS network_support (
 run_id TEXT NOT NULL REFERENCES runs, gene_id TEXT NOT NULL, reference_gene_v4 TEXT NOT NULL,
 distance INTEGER NOT NULL CHECK(distance IN (1,2)), PRIMARY KEY(run_id,gene_id,reference_gene_v4),
 FOREIGN KEY(run_id,gene_id) REFERENCES candidates(run_id,gene_id)
) WITHOUT ROWID;
CREATE TABLE IF NOT EXISTS mapping_exclusions (
 run_id TEXT NOT NULL REFERENCES runs, native_gene_id TEXT NOT NULL, status TEXT NOT NULL,
 PRIMARY KEY(run_id,native_gene_id)
) WITHOUT ROWID;
CREATE TABLE IF NOT EXISTS releases (
 release_id TEXT PRIMARY KEY, parent_release TEXT REFERENCES releases, genome_id TEXT NOT NULL REFERENCES genomes,
 status TEXT NOT NULL CHECK(status IN ('BUILDING','READY')), purpose TEXT NOT NULL, created_at TEXT NOT NULL
);
CREATE TABLE IF NOT EXISTS release_functions (
 release_id TEXT NOT NULL REFERENCES releases, function_id TEXT NOT NULL, run_id TEXT NOT NULL REFERENCES runs,
 PRIMARY KEY(release_id,function_id)
) WITHOUT ROWID;
CREATE INDEX IF NOT EXISTS ix_release_run ON release_functions(run_id,release_id);
CREATE TABLE IF NOT EXISTS active_release (singleton INTEGER PRIMARY KEY CHECK(singleton=1), release_id TEXT NOT NULL REFERENCES releases);
CREATE TABLE IF NOT EXISTS activation_log (id INTEGER PRIMARY KEY, release_id TEXT NOT NULL REFERENCES releases, activated_at TEXT NOT NULL);
