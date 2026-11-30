-- =============================================================================
-- PMSI extraction in DuckDB. Statements are separated by "-- @@name" markers and
-- run in order by file_preparation_duckdb.R. Placeholders {{...}} are filled by R.
-- Semantics reproduce file_preparation.R (stay-level tagging, patient-level
-- earliest age/date per condition) so the old and new outputs can be compared.
-- =============================================================================

-- @@rum
CREATE OR REPLACE TABLE rum AS
SELECT CAST(anonyme AS VARCHAR) AS anonyme,
       CAST(ident   AS VARCHAR) AS ident,
       TRY(make_date(TRY_CAST(annee AS INTEGER), TRY_CAST(mois AS INTEGER), 15)) AS D_discharge,
       TRY_CAST(duree AS INTEGER) AS duree,
       TRY_CAST(age   AS DOUBLE)  AS age,
       NULLIF(trim(dp), '') AS dp,
       NULLIF(trim(dr), '') AS dr
       {{OPT_RUM}}
FROM read_csv({{RUM}}, {{CSV_OPTS}});

-- @@stays
CREATE OR REPLACE TABLE stays AS
SELECT anonyme, ident,
       max(age)         AS age,
       max(D_discharge) AS D_discharge,
       min(D_discharge - duree) AS D_entry
       {{OPT_STAYS}}
FROM rum GROUP BY anonyme, ident;

-- @@dx
CREATE OR REPLACE TABLE dx AS
SELECT anonyme, ident, dp AS code, 'dp_dr' AS scope, 'dx' AS src FROM rum WHERE dp IS NOT NULL
UNION ALL
SELECT anonyme, ident, dr, 'dp_dr', 'dx' FROM rum WHERE dr IS NOT NULL
UNION ALL
SELECT anonyme, ident, code, 'das', 'dx' FROM (
  SELECT CAST(anonyme AS VARCHAR) AS anonyme, CAST(ident AS VARCHAR) AS ident, NULLIF(trim(diag), '') AS code
  FROM read_csv({{DIAG}}, {{CSV_OPTS}})) WHERE code IS NOT NULL
UNION ALL
SELECT anonyme, ident, code, 'ccam', 'proc' FROM (
  SELECT CAST(anonyme AS VARCHAR) AS anonyme, CAST(ident AS VARCHAR) AS ident, NULLIF(trim(acte), '') AS code
  FROM read_csv({{ACTE}}, {{CSV_OPTS}})) WHERE code IS NOT NULL;

-- @@codefreq
CREATE OR REPLACE TABLE codefreq AS
SELECT code, src, count(*) AS n FROM dx GROUP BY code, src;

-- @@code_map
-- Map the (small) vocabulary of distinct codes to conditions, THEN join to the big table.
-- mtype 'exact'  : equality on any source (T2D legacy semantics).
-- mtype 'prefix' : diagnosis codes only (starts_with).
-- mtype 'exclude': prefixes removed from the matches of the same condition
--                  (e.g. K85x without K85.2, which belongs to the AUD target).
CREATE OR REPLACE TABLE code_map AS
WITH m AS (
  SELECT DISTINCT f.code, f.src, c.cond
  FROM codefreq f
  JOIN codedict c
    ON (c.mtype = 'exact'  AND f.code = c.code)
    OR (c.mtype = 'prefix' AND f.src = 'dx' AND starts_with(f.code, c.code)))
SELECT m.* FROM m
WHERE NOT EXISTS (SELECT 1 FROM codedict x
                  WHERE x.mtype = 'exclude' AND x.cond = m.cond AND starts_with(m.code, x.code));

-- @@hits
CREATE OR REPLACE TABLE hits AS
SELECT DISTINCT x.anonyme, x.ident, m.cond, (x.scope = 'dp_dr') AS is_dpdr
FROM dx x JOIN code_map m ON x.code = m.code AND x.src = m.src;

-- @@onset
CREATE OR REPLACE TABLE onset AS
SELECT h.anonyme, h.cond,
       min(s.age)         AS age_all,
       min(s.D_discharge) AS D_all,
       min(s.age)         FILTER (WHERE h.is_dpdr) AS age_dpdr,
       min(s.D_discharge) FILTER (WHERE h.is_dpdr) AS D_dpdr
FROM hits h JOIN stays s ON h.anonyme = s.anonyme AND h.ident = s.ident
GROUP BY h.anonyme, h.cond;

-- @@pat
CREATE OR REPLACE TABLE pat AS
SELECT anonyme,
       min(age)         AS "age.min",
       max(age)         AS "age.max",
       min(D_entry)     AS D_entry,
       max(D_discharge) AS D_discharge
       {{OPT_PAT}}
FROM stays GROUP BY anonyme;

-- @@wide
CREATE OR REPLACE TABLE wide AS
SELECT anonyme,
{{WIDE_SELECT}}
FROM onset GROUP BY anonyme;

-- @@death
CREATE OR REPLACE TABLE death AS
SELECT anonyme, max(make_date(y, m, 15)) AS D_death, TRUE AS death
FROM (
  SELECT CAST(anonyme AS VARCHAR) AS anonyme,
         greatest(coalesce(TRY_CAST(annee AS INTEGER), TRY_CAST("_TEMA002" AS INTEGER)),
                  coalesce(TRY_CAST("_TEMA002" AS INTEGER), TRY_CAST(annee AS INTEGER))) AS y,
         greatest(coalesce(TRY_CAST(mois  AS INTEGER), TRY_CAST("_TEMA004" AS INTEGER)),
                  coalesce(TRY_CAST("_TEMA004" AS INTEGER), TRY_CAST(mois  AS INTEGER))) AS m
  FROM read_csv({{DC}}, {{CSV_OPTS}}))
WHERE y IS NOT NULL AND m IS NOT NULL AND m BETWEEN 1 AND 12
GROUP BY anonyme;

-- @@final
CREATE OR REPLACE TABLE final AS
SELECT p.*, w.* EXCLUDE (anonyme), d.D_death, coalesce(d.death, FALSE) AS death
FROM pat p
LEFT JOIN wide  w USING (anonyme)
LEFT JOIN death d USING (anonyme);
