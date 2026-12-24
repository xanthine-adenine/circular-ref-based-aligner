use std::fmt::Write;

use anyhow::{Context, Result, ensure};
use serde::Serialize;

use crate::sequence::{Oriented, Record, Strand, wrap_sub};

#[derive(Clone, Copy)]
pub struct Site<'a> {
    pub query: Oriented<'a>,
    pub offset: usize,
    pub reference: &'a Record,
    pub position: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Gap {
    Insert,
    Delete,
}

pub trait Scoring: Sync {
    fn substitution(&self, site: Site<'_>) -> i64;
    fn gap_cost(&self, site: Site<'_>, gap: Gap, opening: bool) -> i64;
    fn min_score(&self, read: &Record) -> i64;

    fn requires_qualities(&self) -> bool {
        false
    }
}

#[derive(Clone, Copy, Debug, Serialize)]
pub struct Model {
    pub match_score: i64,
    pub mismatch_score: i64,
    pub gap_open: i64,
    pub gap_extend: i64,
    pub min_score: i64,
}

impl Scoring for Model {
    fn substitution(&self, site: Site<'_>) -> i64 {
        let base = site.query.base(site.offset);
        if matches!(base, b'A' | b'C' | b'G' | b'T')
            && base == site.reference.bases()[site.position]
        {
            self.match_score
        } else {
            self.mismatch_score
        }
    }

    fn gap_cost(&self, _: Site<'_>, _: Gap, opening: bool) -> i64 {
        if opening {
            self.gap_open
        } else {
            self.gap_extend
        }
    }

    fn min_score(&self, _: &Record) -> i64 {
        self.min_score
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash, PartialOrd, Ord)]
pub struct Placement {
    pub reference: usize,
    pub strand: Strand,
    pub start: usize,
    pub span: usize,
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Hit {
    pub placement: Placement,
    pub score: i64,
    pub band: Option<(usize, usize)>,
    pub rescued: bool,
}

#[derive(Debug)]
pub(crate) struct WorkLimit;

impl std::fmt::Display for WorkLimit {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("alignment work limit reached")
    }
}

impl std::error::Error for WorkLimit {}

pub(crate) struct Budget {
    pub used: usize,
    pub limit: usize,
}

impl Budget {
    pub fn charge(&mut self, cells: usize) -> Result<()> {
        ensure!(cells <= self.limit - self.used, WorkLimit);
        self.used += cells;
        Ok(())
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum State {
    Prefix,
    Match,
    Insert,
    Delete,
}

use State::*;

#[derive(Clone, Copy, Debug)]
struct Path {
    score: i64,
    start: usize,
    tied: bool,
    edge: bool,
}

type Cell = [Option<Path>; 4];
type Parents = [State; 4];

fn choose(source: &Cell, states: &[State], parent: &mut State) -> Option<Path> {
    let mut best: Option<Path> = None;
    for &state in states {
        let Some(path) = source[state as usize] else {
            continue;
        };
        match &mut best {
            Some(b) if b.score > path.score => {}
            Some(b) if b.score == path.score => {
                b.tied |= path.tied || b.start != path.start;
                b.edge |= path.edge;
            }
            _ => {
                best = Some(path);
                *parent = state;
            }
        }
    }
    best
}

fn gap_cost(model: &impl Scoring, site: Site<'_>, kind: Gap, opening: bool) -> Result<i64> {
    let cost = model.gap_cost(site, kind, opening);
    ensure!(cost > 0, "gap costs must be positive");
    Ok(cost)
}

fn gap(
    model: &impl Scoring,
    site: Site<'_>,
    kind: Gap,
    source: &Cell,
    parent: &mut State,
) -> Result<Option<Path>> {
    let state = match kind {
        Gap::Insert => Insert,
        Gap::Delete => Delete,
    };
    let mut options = [None; 4];
    for from in [Match, state] {
        if let Some(mut path) = source[from as usize] {
            let cost = gap_cost(model, site, kind, from == Match)?;
            path.score = path
                .score
                .checked_sub(cost)
                .context("alignment score overflow")?;
            options[from as usize] = Some(path);
        }
    }
    Ok(choose(&options, &[Match, state], parent))
}

#[derive(Clone, Copy)]
struct Window {
    origin: usize,
    fixed: Option<usize>,
    last: usize,
    band: Option<usize>,
}

impl Window {
    fn full(start: usize, span: usize) -> Self {
        Self {
            origin: start,
            fixed: Some(0),
            last: span,
            band: None,
        }
    }

    fn width(self) -> usize {
        self.band.map_or(self.last, |h| 2 * h)
    }

    fn left(self, i: usize) -> usize {
        if self.band.is_some() { i } else { 0 }
    }
}

#[derive(Clone, Copy)]
struct Endpoint {
    path: Path,
    end: usize,
    state: State,
}

#[derive(Clone, Copy, Default)]
struct Suffix {
    after_match: Option<i128>,
    after_insert: Option<i128>,
    after_delete: Option<i128>,
}

#[derive(Default)]
pub(crate) struct Rows {
    previous: Vec<Cell>,
    current: Vec<Cell>,
    parents: Vec<Parents>,
    ends: Vec<Endpoint>,
    suffixes: Vec<Suffix>,
}

pub(crate) struct Alignment<'a, M> {
    pub query: Oriented<'a>,
    pub reference: &'a Record,
    pub reference_id: usize,
    pub model: &'a M,
}

#[derive(Default)]
pub(crate) struct Winners {
    pub hits: Vec<Hit>,
    pub edge: bool,
}

impl Winners {
    fn consider(&mut self, hit: Hit, edge: bool) {
        if let Some(previous) = self.hits.first() {
            if previous.score > hit.score {
                return;
            }
            if previous.score < hit.score {
                self.hits.clear();
                self.edge = false;
            }
        }
        self.hits.push(hit);
        self.edge |= edge;
    }
}

impl<M: Scoring> Alignment<'_, M> {
    fn site(&self, window: Window, offset: usize, j: usize) -> Site<'_> {
        Site {
            query: self.query,
            offset,
            reference: self.reference,
            position: (window.origin + j % self.reference.bases().len())
                % self.reference.bases().len(),
        }
    }

    fn pass(&self, window: Window, rows: &mut Rows, budget: Option<&mut Budget>) -> Result<()> {
        let m = self.query.read.bases().len();
        let width = window.width();
        let stride = width.checked_add(1).context("window too large")?;
        let cells = (m + 1).checked_mul(stride).context("window too large")?;
        let trace = budget.is_none();
        if let Some(budget) = budget {
            budget.charge(cells)?;
        } else {
            rows.parents.resize(cells, [Prefix; 4]);
        }
        rows.previous.resize(stride, [None; 4]);
        rows.current.resize(stride, [None; 4]);
        rows.ends.clear();
        for i in 0..=m {
            let left = window.left(i);
            let previous_left = window.left(i.saturating_sub(1));
            rows.current.fill([None; 4]);
            for column in 0..=width.min(window.last.saturating_sub(left)) {
                let j = left + column;
                if j > window.last || window.fixed.is_some_and(|start| j < start) {
                    continue;
                }
                let edge = window.band.is_some() && (column == 0 || column == width);
                if i == 0 {
                    if window.fixed.is_none_or(|start| j == start) {
                        rows.current[column][Prefix as usize] = Some(Path {
                            score: 0,
                            start: j,
                            tied: false,
                            edge,
                        });
                    }
                    continue;
                }

                let mut cell = [None; 4];
                let mut parents = [Prefix; 4];
                let above = j - previous_left;
                if above > 0 {
                    let diagonal = &rows.previous[above - 1];
                    if let Some(mut path) = choose(
                        diagonal,
                        &[Match, Insert, Delete, Prefix],
                        &mut parents[Match as usize],
                    ) {
                        let score = self.model.substitution(self.site(window, i - 1, j - 1));
                        path.score = path
                            .score
                            .checked_add(score)
                            .context("alignment score overflow")?;
                        cell[Match as usize] = Some(path);
                    }
                }

                if let Some(source) = rows.previous.get(above) {
                    let site = self.site(window, i - 1, j);
                    if let Some(mut path) = source[Prefix as usize] {
                        let cost = gap_cost(self.model, site, Gap::Insert, i == 1)?;
                        path.score = path
                            .score
                            .checked_sub(cost)
                            .context("alignment score overflow")?;
                        cell[Prefix as usize] = Some(path);
                    }
                    cell[Insert as usize] = gap(
                        self.model,
                        site,
                        Gap::Insert,
                        source,
                        &mut parents[Insert as usize],
                    )?;
                }

                if column > 0 && i < m {
                    cell[Delete as usize] = gap(
                        self.model,
                        self.site(window, i, j - 1),
                        Gap::Delete,
                        &rows.current[column - 1],
                        &mut parents[Delete as usize],
                    )?;
                }
                if edge {
                    for path in cell.iter_mut().flatten() {
                        path.edge = true;
                    }
                }
                rows.current[column] = cell;
                if trace {
                    rows.parents[i * stride + column] = parents;
                }
                if i == m {
                    let mut state = Match;
                    if let Some(path) = choose(&cell, &[Match, Insert], &mut state) {
                        rows.ends.push(Endpoint {
                            path,
                            end: j,
                            state,
                        });
                    }
                }
            }
            std::mem::swap(&mut rows.previous, &mut rows.current);
        }
        Ok(())
    }

    fn hit(&self, window: Window, end: Endpoint) -> Hit {
        let len = self.reference.bases().len();
        Hit {
            placement: Placement {
                reference: self.reference_id,
                strand: self.query.strand,
                start: (window.origin + end.path.start % len) % len,
                span: end.end - end.path.start,
            },
            score: end.path.score,
            band: window.band.map(|h| (h, end.path.start)),
            rescued: false,
        }
    }

    pub fn fixed_start(
        &self,
        start: usize,
        span: usize,
        rows: &mut Rows,
        budget: &mut Budget,
        mut emit: impl FnMut(Hit),
    ) -> Result<()> {
        let window = Window::full(start, span);
        self.pass(window, rows, Some(budget))?;
        for &end in &rows.ends {
            emit(self.hit(window, end));
        }
        Ok(())
    }

    pub fn fixed_end(
        &self,
        end: usize,
        limit: usize,
        rows: &mut Rows,
        budget: &mut Budget,
        mut emit: impl FnMut(Hit),
    ) -> Result<()> {
        let m = self.query.read.bases().len();
        let len = self.reference.bases().len();
        let columns = limit.checked_add(1).context("window too large")?;
        budget.charge((m + 1).checked_mul(columns).context("window too large")?)?;
        let row = &mut rows.suffixes;
        row.clear();
        row.resize(columns, Suffix::default());
        row[0].after_match = Some(0);
        row[0].after_insert = Some(0);

        // Condition the suffix on the preceding operation so gaps still open at
        // their forward site. Wide sums avoid overflow from reversing the additions.
        for offset in (0..m).rev() {
            let mut diagonal = None;
            let mut right = None;
            for (span, cell) in row.iter_mut().enumerate() {
                let start = wrap_sub(end, span, len);
                let site = Site {
                    query: self.query,
                    offset,
                    reference: self.reference,
                    position: start,
                };
                let aligned = diagonal.map(|s| s + i128::from(self.model.substitution(site)));
                diagonal = cell.after_match;
                let gap = |score: Option<i128>, kind, opening| -> Result<Option<i128>> {
                    score
                        .map(|s| {
                            gap_cost(self.model, site, kind, opening)
                                .map(|cost| s - i128::from(cost))
                        })
                        .transpose()
                };
                let open = aligned.max(gap(cell.after_insert, Gap::Insert, true)?);
                if offset == 0 {
                    if span > 0
                        && let Some(score) = open
                    {
                        emit(Hit {
                            placement: Placement {
                                reference: self.reference_id,
                                strand: self.query.strand,
                                start,
                                span,
                            },
                            score: i64::try_from(score).context("alignment score overflow")?,
                            band: None,
                            rescued: false,
                        });
                    }
                    continue;
                }
                *cell = Suffix {
                    after_match: open.max(gap(right, Gap::Delete, true)?),
                    after_insert: aligned.max(gap(cell.after_insert, Gap::Insert, false)?),
                    after_delete: aligned.max(gap(right, Gap::Delete, false)?),
                };
                right = cell.after_delete;
            }
        }
        Ok(())
    }

    pub fn verify(
        &self,
        candidate: usize,
        span: usize,
        widths: std::ops::RangeInclusive<usize>,
        rows: &mut Rows,
        budget: &mut Budget,
    ) -> Result<Winners> {
        let mut h = *widths.start();
        loop {
            let width = h.checked_mul(2).context("band too large")?;
            let last = width
                .checked_add(self.query.read.bases().len())
                .context("window too large")?;
            let window = Window {
                origin: wrap_sub(candidate, h, self.reference.bases().len()),
                fixed: None,
                last,
                band: Some(h),
            };
            let mut winners = Winners::default();
            let mut fixed = last > span;
            if !fixed {
                self.pass(window, rows, Some(budget))?;
                let best = rows.ends.iter().map(|end| end.path.score).max();
                for &end in &rows.ends {
                    if Some(end.path.score) == best {
                        if end.path.tied {
                            fixed = true;
                            break;
                        }
                        winners.consider(self.hit(window, end), end.path.edge);
                    }
                }
            }
            if fixed {
                winners = Winners::default();
                for j in 0..=width {
                    let single = Window {
                        fixed: Some(j),
                        last: last.min(j.saturating_add(span)),
                        ..window
                    };
                    self.pass(single, rows, Some(budget))?;
                    for &end in &rows.ends {
                        winners.consider(self.hit(single, end), end.path.edge);
                    }
                }
            }
            winners.edge |= winners.hits.is_empty();
            if !winners.edge || h == *widths.end() {
                return Ok(winners);
            }
            h = width.max(1).min(*widths.end());
        }
    }

    pub fn band_score(
        &self,
        candidate: usize,
        half_width: usize,
        target: Placement,
        rows: &mut Rows,
        budget: &mut Budget,
    ) -> Result<Option<i64>> {
        let len = self.reference.bases().len();
        let origin = wrap_sub(candidate, half_width, len);
        let first = wrap_sub(target.start, origin, len);
        let width = 2 * half_width;
        let m = self.query.read.bases().len();
        let mut best = None;
        for start in (first..=width).step_by(len) {
            let Some(last) = start.checked_add(target.span) else {
                break;
            };
            if !(m..=m + width).contains(&last) {
                continue;
            }
            let window = Window {
                origin,
                fixed: Some(start),
                last,
                band: Some(half_width),
            };
            self.pass(window, rows, Some(budget))?;
            if let Some(end) = rows.ends.last().filter(|e| e.end == last) {
                best = best.max(Some(end.path.score));
            }
        }
        Ok(best)
    }

    pub fn cigar(&self, hit: Hit, rows: &mut Rows) -> Result<String> {
        let place = hit.placement;
        let window = match hit.band {
            Some((h, offset)) => Window {
                origin: wrap_sub(place.start, offset, self.reference.bases().len()),
                fixed: Some(offset),
                last: offset + place.span,
                band: Some(h),
            },
            None => Window::full(place.start, place.span),
        };
        self.pass(window, rows, None)?;
        let endpoint = rows.ends.last().context("unreachable traceback endpoint")?;
        ensure!(
            endpoint.end == window.last && endpoint.path.score == hit.score,
            "traceback score mismatch"
        );
        let mut state = endpoint.state;
        let mut i = self.query.read.bases().len();
        let mut j = window.last;
        let mut runs = Vec::new();
        while i > 0 {
            let parent =
                rows.parents[i * (window.width() + 1) + j - window.left(i)][state as usize];
            let op = match state {
                Prefix | Insert => {
                    i -= 1;
                    'I'
                }
                Match => {
                    i -= 1;
                    j -= 1;
                    'M'
                }
                Delete => {
                    j -= 1;
                    'D'
                }
            };
            match runs.last_mut() {
                Some((last, count)) if *last == op => *count += 1,
                _ => runs.push((op, 1usize)),
            }
            state = parent;
        }
        ensure!(Some(j) == window.fixed, "traceback start mismatch");
        let mut cigar = String::new();
        for (op, count) in runs.into_iter().rev() {
            write!(cigar, "{count}{op}")?;
        }
        Ok(cigar)
    }
}

pub(crate) fn exhaustive(
    references: &[Record],
    read: &Record,
    model: &impl Scoring,
    max_span: Option<usize>,
    rows: &mut Rows,
    budget: &mut Budget,
    mut emit: impl FnMut(Hit),
) -> Result<()> {
    let work = references.iter().try_fold(0usize, |total, reference| {
        let len = reference.bases().len();
        let columns = max_span.unwrap_or(len).checked_add(1)?;
        let cells = (read.bases().len() + 1)
            .checked_mul(columns)?
            .checked_mul(len)?
            .checked_mul(2)?;
        total.checked_add(cells)
    });
    ensure!(
        work.is_some_and(|n| n <= budget.limit - budget.used),
        WorkLimit
    );
    for (reference_id, reference) in references.iter().enumerate() {
        let len = reference.bases().len();
        let span = max_span.unwrap_or(len);
        for strand in Strand::BOTH {
            let alignment = Alignment {
                query: read.oriented(strand),
                reference,
                reference_id,
                model,
            };
            for start in 0..len {
                alignment.fixed_start(start, span, rows, budget, &mut emit)?;
            }
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    const SIMPLE: Model = Model {
        match_score: 3,
        mismatch_score: -4,
        gap_open: 2,
        gap_extend: 1,
        min_score: 0,
    };

    fn record(s: &str) -> Record {
        Record::new("test", s, None).unwrap()
    }

    fn unlimited() -> Budget {
        Budget {
            used: 0,
            limit: usize::MAX,
        }
    }

    fn enumerate(
        read: &[u8],
        reference: &[u8],
        last: u8,
        score: i64,
        column: usize,
        width: usize,
    ) -> Option<i64> {
        if read.is_empty() && reference.is_empty() {
            return (last != b'D').then_some(score);
        }
        let mut best = None;
        if !read.is_empty() && !reference.is_empty() {
            let substitution = if read[0] == reference[0] { 3 } else { -4 };
            best = enumerate(
                &read[1..],
                &reference[1..],
                b'M',
                score + substitution,
                column,
                width,
            );
        }
        if column > 0 && !read.is_empty() && last != b'D' {
            let cost = if last == b'I' { 1 } else { 2 };
            best = best.max(enumerate(
                &read[1..],
                reference,
                b'I',
                score - cost,
                column - 1,
                width,
            ));
        }
        if column < width && !reference.is_empty() && matches!(last, b'M' | b'D') {
            let cost = if last == b'D' { 1 } else { 2 };
            best = best.max(enumerate(
                read,
                &reference[1..],
                b'D',
                score - cost,
                column + 1,
                width,
            ));
        }
        best
    }

    fn replay(cigar: &str, read: &[u8], reference: &[u8]) -> i64 {
        let (mut i, mut j, mut total, mut n) = (0, 0, 0, 0);
        for c in cigar.bytes() {
            if c.is_ascii_digit() {
                n = n * 10 + usize::from(c - b'0');
                continue;
            }
            assert!(n > 0);
            match c {
                b'M' => {
                    for _ in 0..n {
                        total += if read[i] == reference[j] { 3 } else { -4 };
                        i += 1;
                        j += 1;
                    }
                }
                b'I' | b'D' => {
                    total -= n as i64 + 1;
                    if c == b'I' { i += n } else { j += n }
                }
                _ => panic!(),
            }
            n = 0;
        }
        assert_eq!((i, j), (read.len(), reference.len()));
        total
    }

    #[test]
    fn all_short_paths_agree_with_exhaustive_scores_and_traceback() {
        let mut rows = Rows::default();
        for reference in [record("A"), record("AC"), record("ACCG"), record("TGACA")] {
            for m in 1..=5 {
                for bits in 0..1 << m {
                    let bases = (0..m)
                        .map(|i| if bits & (1 << i) == 0 { b'A' } else { b'C' })
                        .collect::<Vec<_>>();
                    let read = Record::new("q", bases, None).unwrap();
                    let mut hits = Vec::new();
                    exhaustive(
                        std::slice::from_ref(&reference),
                        &read,
                        &SIMPLE,
                        Some(5),
                        &mut rows,
                        &mut unlimited(),
                        |hit| hits.push(hit),
                    )
                    .unwrap();
                    for strand in Strand::BOTH {
                        let query = read.oriented(strand);
                        let alignment = Alignment {
                            query,
                            reference: &reference,
                            reference_id: 0,
                            model: &SIMPLE,
                        };
                        let oriented = (0..m).map(|i| query.base(i)).collect::<Vec<_>>();
                        for start in 0..reference.bases().len() {
                            for span in 1..=5 {
                                let place = Placement {
                                    reference: 0,
                                    strand,
                                    start,
                                    span,
                                };
                                let bases = reference
                                    .bases()
                                    .iter()
                                    .copied()
                                    .cycle()
                                    .skip(start)
                                    .take(span)
                                    .collect::<Vec<_>>();
                                let hit = hits.iter().find(|h| h.placement == place);
                                assert_eq!(
                                    hit.map(|h| h.score),
                                    enumerate(&oriented, &bases, b'-', 0, m, m + span)
                                );
                                if let Some(&hit) = hit {
                                    let cigar = alignment.cigar(hit, &mut rows).unwrap();
                                    assert_eq!(replay(&cigar, &oriented, &bases), hit.score);
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn fixed_ends_recover_every_forward_score_with_site_specific_gaps() {
        struct Weighted;

        impl Scoring for Weighted {
            fn substitution(&self, site: Site<'_>) -> i64 {
                SIMPLE.substitution(site) * i64::from(site.query.quality(site.offset).unwrap())
            }

            fn gap_cost(&self, site: Site<'_>, gap: Gap, opening: bool) -> i64 {
                let weight = match (gap, opening) {
                    (Gap::Insert, true) => 7,
                    (Gap::Insert, false) => 3,
                    (Gap::Delete, true) => 5,
                    (Gap::Delete, false) => 1,
                };
                1 + ((site.offset + 3 * site.position) * weight % 11) as i64
            }

            fn min_score(&self, _: &Record) -> i64 {
                i64::MIN
            }
        }

        let mut rows = Rows::default();
        for reference in [record("A"), record("CGT"), record("TAAGA")] {
            let len = reference.bases().len();
            let limit = 2 * len + 1;
            for m in 1..=8 {
                let read =
                    Record::new("q", &b"CCAGTATC"[..m], Some((1..=m as u8).collect())).unwrap();
                let mut expected = Vec::new();
                exhaustive(
                    std::slice::from_ref(&reference),
                    &read,
                    &Weighted,
                    Some(limit),
                    &mut rows,
                    &mut unlimited(),
                    |h| expected.push((h.placement, h.score)),
                )
                .unwrap();
                let mut actual = Vec::new();
                for strand in Strand::BOTH {
                    let alignment = Alignment {
                        query: read.oriented(strand),
                        reference: &reference,
                        reference_id: 0,
                        model: &Weighted,
                    };
                    for end in 0..len {
                        alignment
                            .fixed_end(end, limit, &mut rows, &mut unlimited(), |h| {
                                actual.push((h.placement, h.score))
                            })
                            .unwrap();
                    }
                }
                actual.sort_unstable();
                assert_eq!(actual, expected, "reference={reference:?}, m={m}");
            }
        }
    }

    #[test]
    fn banded_winners_match_every_allowed_short_path() {
        use std::collections::BTreeSet;
        let mut rows = Rows::default();
        let reference = record("ATAAC");
        let len = reference.bases().len();
        for read in ["A", "CA", "ATA", "ATTA", "ACCTA"].map(record) {
            let alignment = Alignment {
                query: read.oriented(Strand::Forward),
                reference: &reference,
                reference_id: 0,
                model: &SIMPLE,
            };
            for candidate in 0..len {
                for h in 0..=3 {
                    for limit in [1, 3, 5, 12] {
                        let winners = alignment
                            .verify(candidate, limit, h..=h, &mut rows, &mut unlimited())
                            .unwrap();
                        let mut expected = BTreeSet::new();
                        for j in 0..=2 * h {
                            let start = (candidate + len - h + j) % len;
                            let bases = reference
                                .bases()
                                .iter()
                                .copied()
                                .cycle()
                                .skip(start)
                                .take(limit)
                                .collect::<Vec<_>>();
                            for span in 1..=limit {
                                if let Some(score) =
                                    enumerate(read.bases(), &bases[..span], b'-', 0, j, 2 * h)
                                {
                                    expected.insert((score, start, span));
                                }
                            }
                        }
                        for start in 0..len {
                            for span in 1..=limit {
                                let target = Placement {
                                    reference: 0,
                                    strand: Strand::Forward,
                                    start,
                                    span,
                                };
                                let score = expected
                                    .iter()
                                    .filter(|&&(_, s, n)| s == start && n == span)
                                    .map(|&(score, _, _)| score)
                                    .max();
                                assert_eq!(
                                    alignment
                                        .band_score(
                                            candidate,
                                            h,
                                            target,
                                            &mut rows,
                                            &mut unlimited()
                                        )
                                        .unwrap(),
                                    score,
                                    "{read:?}, c={candidate}, h={h}, target={target:?}"
                                );
                            }
                        }
                        if let Some(&(best, _, _)) = expected.last() {
                            expected.retain(|t| t.0 == best);
                        }
                        let mut actual = BTreeSet::new();
                        for hit in winners.hits {
                            let p = hit.placement;
                            let bases = reference
                                .bases()
                                .iter()
                                .copied()
                                .cycle()
                                .skip(p.start)
                                .take(p.span)
                                .collect::<Vec<_>>();
                            let cigar = alignment.cigar(hit, &mut rows).unwrap();
                            assert_eq!(replay(&cigar, read.bases(), &bases), hit.score);
                            actual.insert((hit.score, p.start, p.span));
                        }
                        assert_eq!(
                            expected, actual,
                            "{read:?}, c={candidate}, h={h}, B={limit}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn origin_indels_and_span_cap() {
        let reference = record("GTCAC");
        for (read, start, span, expected) in [
            ("ACTGT", 3, 4, "2M1I2M"),
            ("ACTC", 3, 5, "2M1D2M"),
            ("ACGT", 3, 4, "4M"),
            ("TACGTA", 3, 4, "1I4M1I"),
        ] {
            let read = record(read);
            let mut rows = Rows::default();
            let align = Alignment {
                query: read.oriented(Strand::Forward),
                reference: &reference,
                reference_id: 0,
                model: &SIMPLE,
            };
            let mut hits = Vec::new();
            align
                .fixed_start(start, span, &mut rows, &mut unlimited(), |h| hits.push(h))
                .unwrap();
            assert!(hits.iter().all(|h| h.placement.span <= span));
            let hit = *hits.last().unwrap();
            assert_eq!(align.cigar(hit, &mut rows).unwrap(), expected);
        }
    }

    #[test]
    fn score_overflow_is_an_error() {
        let model = Model {
            match_score: i64::MAX,
            ..SIMPLE
        };
        let err = exhaustive(
            &[record("AA")],
            &record("AA"),
            &model,
            None,
            &mut Rows::default(),
            &mut unlimited(),
            |_| {},
        )
        .unwrap_err();
        assert!(err.to_string().contains("overflow"));
    }
}
