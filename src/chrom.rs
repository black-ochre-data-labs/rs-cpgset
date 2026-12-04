//! Dense chromosome name interning.

use std::hash::{Hash, Hasher};

use rustc_hash::{FxHashMap, FxHasher};

/// Maps chromosome names to dense integer IDs.
///
/// Name bytes are stored once in `names`. The hash map keys are hashes only;
/// equality is checked against `names` (with a linear scan on the rare hash
/// collision).
pub struct ChromInterner {
    by_hash: FxHashMap<u64, u32>,
    names: Vec<Vec<u8>>,
}

fn hash_name(name: &[u8]) -> u64 {
    let mut hasher = FxHasher::default();
    name.hash(&mut hasher);
    hasher.finish()
}

impl ChromInterner {
    /// Returns an empty chromosome table.
    pub fn new() -> Self {
        Self {
            by_hash: FxHashMap::default(),
            names: Vec::new(),
        }
    }

    /// Returns the interned ID for `name`, allocating one if needed.
    pub fn id(&mut self, name: &[u8]) -> u32 {
        let h = hash_name(name);
        if let Some(&id) = self.by_hash.get(&h) {
            if self.names[id as usize] == name {
                return id;
            }
            for (i, n) in self.names.iter().enumerate() {
                if n.as_slice() == name {
                    return i as u32;
                }
            }
        }
        let id = self.names.len() as u32;
        self.names.push(name.to_vec());
        self.by_hash.entry(h).or_insert(id);
        id
    }

    /// Returns the ID for a known name without allocating.
    pub fn lookup(&self, name: &[u8]) -> Option<u32> {
        let h = hash_name(name);
        if let Some(&id) = self.by_hash.get(&h) {
            if self.names[id as usize] == name {
                return Some(id);
            }
            for (i, n) in self.names.iter().enumerate() {
                if n.as_slice() == name {
                    return Some(i as u32);
                }
            }
        }
        None
    }

    /// Returns the chromosome name bytes for `id`.
    pub fn name(&self, id: u32) -> &[u8] {
        &self.names[id as usize]
    }

    /// Number of known chromosomes.
    pub fn len(&self) -> usize {
        self.names.len()
    }

    pub fn is_empty(&self) -> bool {
        self.names.is_empty()
    }
}

impl Default for ChromInterner {
    fn default() -> Self {
        Self::new()
    }
}
