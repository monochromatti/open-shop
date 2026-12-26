//! Costs of starting and stopping a release into a river.

use crate::Series;
use serde::{Deserialize, Serialize};

/// A river runs while it carries at least the smallest flow that a limit
/// states for a running river. Otherwise it is dry.
#[derive(Clone, Debug, Default, Serialize, Deserialize)]
#[serde(default, deny_unknown_fields)]
pub struct RiverOperation {
    /// Cost of each start and stop.
    pub startup_cost: Series,
    pub shutdown_cost: Series,
}
