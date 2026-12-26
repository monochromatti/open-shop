//! Hydraulic cells inside unchanged operating intervals.
//!
//! Rates are projected by duration-weighted means and storage states by their
//! original time vertices. Holding a control
//! and projecting it back is the identity.
use crate::Error;
use std::ops::{Add, Mul, Range};

pub(crate) fn check_grid(grid: &[f64]) -> Result<(), Error> {
    if grid.len() < 2
        || !grid.iter().all(|t| t.is_finite())
        || !grid
            .windows(2)
            .all(|w| w[1] > w[0] && (3600. * (w[1] - w[0])).is_finite())
    {
        Err(Error::Input(
            "time grids must have finite ordered edges and durations".into(),
        ))
    } else {
        Ok(())
    }
}

#[derive(Clone)]
pub(crate) struct TimeDiscretization {
    pub grid: Vec<f64>,
    pub interval: Vec<usize>,
    pub vertices: Vec<usize>,
    pub cells: Vec<Range<usize>>,
    pub dt: Vec<f64>,
    pub duration: Vec<f64>,
}
/// Apply `f` to each row and its index.
pub(crate) fn map_rows<T, R>(
    rows: &[T],
    mut f: impl FnMut(usize, &T) -> Result<R, Error>,
) -> Result<Vec<R>, Error> {
    let rows = rows.iter().enumerate();
    rows.map(|(i, row)| f(i, row)).collect()
}

impl TimeDiscretization {
    pub fn new(operating: &[f64], hydraulic: &[f64]) -> Result<Self, Error> {
        check_grid(operating)?;
        check_grid(hydraulic)?;
        if operating.first() != hydraulic.first() || operating.last() != hydraulic.last() {
            return Err(Error::Input(
                "hydraulic and operating grids must span the same horizon".into(),
            ));
        }
        let vertices = operating
            .iter()
            .map(|&time| {
                let k = hydraulic.partition_point(|&t| t < time);
                if hydraulic.get(k) != Some(&time) {
                    Err(Error::Input(
                        "hydraulic grid must retain every operating boundary".into(),
                    ))
                } else {
                    Ok(k)
                }
            })
            .collect::<Result<Vec<_>, _>>()?;
        let cells: Vec<_> = vertices.windows(2).map(|v| v[0]..v[1]).collect();
        let mut interval = vec![0; hydraulic.len() - 1];
        for (j, cells) in cells.iter().enumerate() {
            interval[cells.clone()].fill(j);
        }
        Ok(Self {
            grid: hydraulic.to_vec(),
            interval,
            vertices,
            cells,
            dt: hydraulic.windows(2).map(|w| w[1] - w[0]).collect(),
            duration: operating.windows(2).map(|w| w[1] - w[0]).collect(),
        })
    }
    /// Merge pairs of neighboring numerical cells without removing any
    /// operating boundary. Controls retain exactly their original intervals.
    pub fn coarsened_grid(&self) -> Vec<f64> {
        let mut grid = vec![self.grid[0]];
        for cells in &self.cells {
            grid.extend(
                (cells.start + 2..cells.end)
                    .step_by(2)
                    .map(|i| self.grid[i]),
            );
            grid.push(self.grid[cells.end]);
        }
        grid
    }

    pub fn cell_at(&self, time: f64) -> usize {
        self.grid
            .partition_point(|&t| t <= time)
            .saturating_sub(1)
            .min(self.dt.len() - 1)
    }
    pub fn mean_row<D: Copy + Add<Output = D> + Mul<f64, Output = D>>(
        &self,
        row: &[D],
        zero: D,
    ) -> Result<Vec<D>, Error> {
        if row.len() != self.dt.len() {
            return Err(Error::Input(
                "rate columns must match hydraulic cells".into(),
            ));
        }
        Ok(self
            .cells
            .iter()
            .enumerate()
            .map(|(j, cells)| {
                cells.clone().fold(zero, |sum, k| {
                    sum + row[k] * (self.dt[k] / self.duration[j])
                })
            })
            .collect())
    }
    pub fn means<D: Copy + Add<Output = D> + Mul<f64, Output = D>>(
        &self,
        rates: &[Vec<D>],
        zero: D,
    ) -> Result<Vec<Vec<D>>, Error> {
        rates.iter().map(|row| self.mean_row(row, zero)).collect()
    }
    /// Duration-weighted projection between partitions of the same horizon.
    pub fn project_rates(&self, row: &[f64], target: &Self) -> Result<Vec<f64>, Error> {
        if row.len() != self.dt.len()
            || self.grid.first() != target.grid.first()
            || self.grid.last() != target.grid.last()
        {
            return Err(Error::Input("incompatible rate partitions".into()));
        }
        if self.grid == target.grid {
            return Ok(row.to_vec());
        }
        let mut k = 0;
        Ok(target
            .grid
            .windows(2)
            .map(|w| {
                let mut a = w[0];
                let mut volume = 0.;
                while a < w[1] {
                    while self.grid[k + 1] <= a && k + 1 < self.dt.len() {
                        k += 1;
                    }
                    let b = w[1].min(self.grid[k + 1]);
                    volume += row[k] * (b - a);
                    a = b;
                }
                volume / (w[1] - w[0])
            })
            .collect())
    }
    /// Linear interpolation of states; common vertices are retained exactly.
    pub fn project_states(&self, row: &[f64], target: &Self) -> Result<Vec<f64>, Error> {
        if row.len() != self.grid.len()
            || self.grid.first() != target.grid.first()
            || self.grid.last() != target.grid.last()
        {
            return Err(Error::Input("incompatible state partitions".into()));
        }
        if self.grid == target.grid {
            return Ok(row.to_vec());
        }
        Ok(target
            .grid
            .iter()
            .map(|&time| {
                let k = self.cell_at(time);
                let f = (time - self.grid[k]) / self.dt[k];
                row[k] * (1. - f) + row[k + 1] * f
            })
            .collect())
    }
    pub fn states<D: Clone>(&self, states: &[Vec<D>]) -> Result<Vec<Vec<D>>, Error> {
        if states.iter().any(|row| row.len() != self.grid.len()) {
            return Err(Error::Input(
                "state columns must match hydraulic vertices".into(),
            ));
        }
        Ok(states
            .iter()
            .map(|row| self.vertices.iter().map(|&k| row[k].clone()).collect())
            .collect())
    }
    pub fn hold_row<D: Clone>(&self, controls: &[D]) -> Result<Vec<D>, Error> {
        if controls.len() != self.duration.len() {
            return Err(Error::Input(
                "control columns must match operating intervals".into(),
            ));
        }
        Ok(self.interval.iter().map(|&j| controls[j].clone()).collect())
    }

    pub fn hold<D: Clone>(&self, controls: &[Vec<D>]) -> Result<Vec<Vec<D>>, Error> {
        controls.iter().map(|row| self.hold_row(row)).collect()
    }
}

pub(crate) fn bisect(grid: &[f64]) -> Vec<f64> {
    let mut fine = Vec::with_capacity(2 * grid.len() - 1);
    for w in grid.windows(2) {
        fine.push(w[0]);
        let middle = w[0] + (w[1] - w[0]) / 2.;
        if w[0] < middle && middle < w[1] {
            fine.push(middle);
        }
    }
    fine.push(*grid.last().unwrap());
    fine
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn held_rates_preserve_original_discharge_means_and_water_volume() {
        let m = TimeDiscretization::new(&[0., 0.75, 2.], &[0., 0.25, 0.5, 0.75, 1.25, 2.]).unwrap();
        let controls = vec![vec![12., 30.], vec![7., 9.]];
        let fine = m.hold(&controls).unwrap();
        let means = m.means(&fine, 0.).unwrap();
        for (row, original) in means.iter().zip(&controls) {
            for (q, expected) in row.iter().zip(original) {
                assert!((q - expected).abs() < 1e-12);
            }
        }
        for (row, original) in fine.iter().zip(&controls) {
            let fine_volume: f64 = row.iter().zip(&m.dt).map(|(q, dt)| 3600. * q * dt).sum();
            let original_volume: f64 = original
                .iter()
                .zip(&m.duration)
                .map(|(q, dt)| 3600. * q * dt)
                .sum();
            assert!((fine_volume - original_volume).abs() < 1e-8);
        }
    }
    #[test]
    fn time_averages_preserve_energy_and_state_projection_retains_operating_edges() {
        let m = TimeDiscretization::new(&[0., 1., 3.], &[0., 0.25, 1., 2., 3.]).unwrap();
        let power = vec![vec![4., 8., 12., 20.]];
        let average = m.means(&power, 0.).unwrap();
        assert!((average[0][0] - 7.).abs() < 1e-12 && (average[0][1] - 16.).abs() < 1e-12);
        let storage = vec![m.grid.iter().map(|t| 1e6 - 3600. * 10. * t).collect()];
        let states = m.states(&storage).unwrap();
        assert!((states[0][0] - states[0][1] - 36000.).abs() < 1e-8);
        assert!((states[0][1] - states[0][2] - 72000.).abs() < 1e-8);
    }
    #[test]
    fn invalid_partitions_and_incompatible_quantity_axes_are_rejected() {
        for grid in [
            vec![0., 2.],
            vec![0., 1., 1., 2.],
            vec![0., f64::NAN, 2.],
            vec![0., 1., 3.],
        ] {
            assert!(TimeDiscretization::new(&[0., 1., 2.], &grid).is_err());
        }
        let m = TimeDiscretization::new(&[0., 2.], &[0., 1., 2.]).unwrap();
        assert!(m.means(&[vec![1.]], 0.).is_err());
        assert!(m.states(&[vec![1., 2.]]).is_err());
        assert!(m.hold(&[vec![1., 2.]]).is_err());
    }
}
