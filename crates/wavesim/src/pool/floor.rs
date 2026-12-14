//! Pool floors, as a slice sees them: straight ramps, then a shelf.

use crate::Error;
use crate::slice::FLAT;

/// A made-up pool floor: from the flat water the wave starts on, one or more straight ramps,
/// each rising to a given depth, then a flat reef shelf to the wall. A pool's floor is designed,
/// not surveyed, so this is the seabed exactly; only the wave is a stand-in (a solitary wave for
/// the single wave a pool's wave-maker sends).
#[derive(Clone, Debug, PartialEq)]
pub struct PoolBed {
    /// The ramps from offshore inwards, each as how far it runs for each metre it rises (10 is a
    /// 1 in 10 slope) and the depth it rises to, m.
    pub ramps: Vec<(f64, f64)>,
    /// How long the flat shelf after the last ramp is, m; `None` for six offshore depths, as on
    /// the reef case, so the lip lands well short of the wall.
    pub shelf: Option<f64>,
}

impl PoolBed {
    /// Ramps written as `run:depth`, e.g. `["10:1.2", "4:0.9"]`: 1 in 10 up to 1.2 m deep, then
    /// 1 in 4 up to 0.9 m.
    pub fn parse(ramps: &[String], shelf: Option<f64>) -> Result<Self, Error> {
        let ramps = ramps
            .iter()
            .map(|r| {
                let bad = || {
                    Error::Setup(format!(
                        "--ramp {r}: write it as run:depth, e.g. 10:1.2 for a 1 in 10 slope up \
                         to 1.2 m deep"
                    ))
                };
                let (run, depth) = r.split_once(':').ok_or_else(bad)?;
                Ok((
                    run.trim().parse().map_err(|_| bad())?,
                    depth.trim().parse().map_err(|_| bad())?,
                ))
            })
            .collect::<Result<Vec<(f64, f64)>, Error>>()?;
        Ok(PoolBed { ramps, shelf })
    }

    /// Whether this floor makes sense under water `depth` deep offshore: at least one ramp, each
    /// rising (to a shallower depth than the one before, but still under water) at no steeper
    /// than 1 in 1, and a shelf of some length.
    pub fn check(&self, depth: f64) -> Result<(), Error> {
        if self.ramps.is_empty() {
            return Err(Error::Setup(
                "a pool needs at least one --ramp, e.g. --ramp 10:1.2".into(),
            ));
        }
        let mut above = depth;
        for &(run, to) in &self.ramps {
            if !(run.is_finite() && run >= 1.0) {
                return Err(Error::Setup(format!(
                    "a ramp running {run} m per metre it rises: it must be 1 (45 degrees) or more"
                )));
            }
            if !(to > 0.0 && to < above) {
                return Err(Error::Setup(format!(
                    "a ramp up to {to} m deep after water {above} m deep: each ramp must rise to \
                     a shallower depth, still above 0"
                )));
            }
            above = to;
        }
        if let Some(s) = self.shelf
            && !(s.is_finite() && s > 0.0)
        {
            return Err(Error::Setup(format!("a shelf {s} m long")));
        }
        Ok(())
    }

    /// A name for the floor, from its ramps: `pool-10to1.2-4to0.9`.
    pub fn label(&self) -> String {
        let ramps: Vec<String> = self
            .ramps
            .iter()
            .map(|(run, to)| format!("{run}to{to}"))
            .collect();
        format!("pool-{}", ramps.join("-"))
    }

    /// The floor as `(x, depth)` points, for water `depth` deep offshore.
    pub fn profile(&self, depth: f64) -> Vec<(f64, f64)> {
        let toe = FLAT * depth;
        let mut p = vec![(0.0, depth), (toe, depth)];
        let (mut x, mut above) = (toe, depth);
        for &(run, to) in &self.ramps {
            x += run * (above - to);
            p.push((x, to));
            above = to;
        }
        p.push((x + self.shelf.unwrap_or(6.0 * depth), above));
        p
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::slice::Case;

    #[test]
    fn a_pool_floor_is_its_ramps_then_a_shelf() {
        let ramps = ["10:1.2".to_string(), " 4 : 0.9 ".to_string()];
        let bed = PoolBed::parse(&ramps, None).unwrap();
        assert_eq!(bed.ramps, vec![(10.0, 1.2), (4.0, 0.9)]);
        assert_eq!(bed.label(), "pool-10to1.2-4to0.9");
        bed.check(3.0).unwrap();
        let p = bed.profile(3.0);
        // 45 m of flat water, 18 m of 1 in 10 up to 1.2 m, 1.2 m of 1 in 4 up to 0.9 m, then
        // six depths of shelf.
        let want = [
            (0.0, 3.0),
            (45.0, 3.0),
            (63.0, 1.2),
            (64.2, 0.9),
            (82.2, 0.9),
        ];
        assert_eq!(p.len(), want.len());
        for (got, want) in p.iter().zip(want) {
            assert!(
                (got.0 - want.0).abs() < 1e-9 && (got.1 - want.1).abs() < 1e-12,
                "{p:?}"
            );
        }
        // One ramp to 0.12 of the depth is the reef case.
        let reef = PoolBed::parse(&["10:0.96".to_string()], None).unwrap();
        let (a, b) = (reef.profile(8.0), Case::Reef.profile(8.0));
        assert!(
            a.iter()
                .zip(&b)
                .all(|(p, q)| (p.0 - q.0).abs() < 1e-9 && p.1 == q.1),
            "{a:?}"
        );
        let short = PoolBed {
            shelf: Some(5.0),
            ..bed
        };
        assert!((short.profile(3.0)[4].0 - 69.2).abs() < 1e-9);
    }

    #[test]
    fn a_pool_floor_that_cannot_be_is_refused_with_a_reason() {
        let parse =
            |r: &[&str]| PoolBed::parse(&r.iter().map(|s| s.to_string()).collect::<Vec<_>>(), None);
        for bad in ["10", "10:x", "1.2"] {
            let e = parse(&[bad]).unwrap_err().to_string();
            assert!(e.contains("run:depth"), "{bad}: {e}");
        }
        let refused =
            |r: &[&str], depth: f64| parse(r).unwrap().check(depth).unwrap_err().to_string();
        assert!(refused(&[], 3.0).contains("at least one"));
        assert!(refused(&["10:3.5"], 3.0).contains("shallower"));
        assert!(refused(&["10:1.2", "4:1.5"], 3.0).contains("shallower"));
        assert!(refused(&["10:0"], 3.0).contains("above 0"));
        assert!(refused(&["0.5:1.2"], 3.0).contains("45 degrees"));
        let no_shelf = PoolBed {
            shelf: Some(0.0),
            ..parse(&["10:1.2"]).unwrap()
        };
        assert!(
            no_shelf
                .check(3.0)
                .unwrap_err()
                .to_string()
                .contains("shelf")
        );
    }
}
