use serde::{Deserialize, Serialize};
use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use thiserror::Error;

pub const OFFICIAL_TOPPAR_URLS: &[(&str, &str)] = &[
    (
        "CHARMM36 CGenFF 5.0 (toppar_c36_feb26)",
        "https://mackerell.umaryland.edu/download.php?filename=CHARMM_ff_params_files/toppar_c36_feb26.tgz",
    ),
    (
        "CHARMM36 CGenFF 4.6 (toppar_c36_jul24)",
        "https://mackerell.umaryland.edu/download.php?filename=CHARMM_ff_params_files/toppar_c36_jul24.tgz",
    ),
];

#[derive(Debug, Error)]
pub enum TopparFetchError {
    #[error("failed to create cache directory {0}: {1}")]
    Io(String, #[source] std::io::Error),
    #[error("download failed from all official MacKerell Lab mirrors: {0}")]
    DownloadFailed(String),
    #[error("archive extracted but top_all36_cgenff.rtf / par_all36_cgenff.prm were not found")]
    FilesMissingInArchive,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CachedTopparPaths {
    pub label: String,
    pub cache_dir: PathBuf,
    pub rtf_path: PathBuf,
    pub prm_path: PathBuf,
}

pub fn default_cache_dir() -> PathBuf {
    if let Ok(custom) = std::env::var("KEKULE_CACHE_DIR") {
        if !custom.trim().is_empty() {
            return PathBuf::from(custom);
        }
    }
    if let Ok(home) = std::env::var("HOME") {
        return PathBuf::from(home).join(".cache").join("kekule").join("toppar");
    }
    PathBuf::from(".kekule-cache").join("toppar")
}

/// Check whether official public `top_all36_cgenff.rtf` and `par_all36_cgenff.prm`
/// are already cached locally.
pub fn find_cached_official_toppar() -> Option<CachedTopparPaths> {
    let dir = default_cache_dir();
    let rtf_path = dir.join("top_all36_cgenff.rtf");
    let prm_path = dir.join("par_all36_cgenff.prm");
    if rtf_path.exists() && prm_path.exists() {
        let label = fs::read_to_string(dir.join("SOURCE.txt"))
            .ok()
            .map(|s| s.trim().to_string())
            .filter(|s| !s.is_empty())
            .unwrap_or_else(|| "Official CHARMM36 CGenFF (cached)".to_string());
        Some(CachedTopparPaths {
            label,
            cache_dir: dir,
            rtf_path,
            prm_path,
        })
    } else {
        None
    }
}

/// Download and cache the public MacKerell Lab CHARMM36 CGenFF topology & parameter files
/// (`top_all36_cgenff.rtf` + `par_all36_cgenff.prm`) into `~/.cache/cgenff-rs/toppar/`.
pub fn fetch_official_cgenff_toppar(force: bool) -> Result<CachedTopparPaths, TopparFetchError> {
    if !force {
        if let Some(existing) = find_cached_official_toppar() {
            return Ok(existing);
        }
    }

    let dir = default_cache_dir();
    fs::create_dir_all(&dir).map_err(|e| TopparFetchError::Io(dir.display().to_string(), e))?;

    let tmp_archive = dir.join("toppar_download.tgz");
    let extract_dir = dir.join("_extract_tmp");
    let _ = fs::remove_dir_all(&extract_dir);
    fs::create_dir_all(&extract_dir)
        .map_err(|e| TopparFetchError::Io(extract_dir.display().to_string(), e))?;

    let mut last_err = String::new();
    let mut chosen_label = String::new();

    for &(label, url) in OFFICIAL_TOPPAR_URLS {
        let status = Command::new("curl")
            .args([
                "-fsSL",
                "--connect-timeout",
                "15",
                "--max-time",
                "180",
                "-o",
                tmp_archive.to_str().unwrap_or("toppar.tgz"),
                url,
            ])
            .output();

        match status {
            Ok(out) if out.status.success() && tmp_archive.exists() => {
                // Verify non-trivial archive size (>100 KB)
                let size = fs::metadata(&tmp_archive).map(|m| m.len()).unwrap_or(0);
                if size > 100_000 {
                    chosen_label = label.to_string();
                    break;
                } else {
                    last_err = format!("{} returned small payload ({} bytes)", url, size);
                }
            }
            Ok(out) => {
                last_err = String::from_utf8_lossy(&out.stderr).trim().to_string();
            }
            Err(e) => {
                last_err = format!("failed to run curl: {}", e);
            }
        }
    }

    if chosen_label.is_empty() {
        let _ = fs::remove_file(&tmp_archive);
        let _ = fs::remove_dir_all(&extract_dir);
        return Err(TopparFetchError::DownloadFailed(last_err));
    }

    // Extract only top_all36_cgenff.rtf and par_all36_cgenff.prm (fast, avoids unpacking GBs)
    let tar_out = Command::new("tar")
        .args([
            "-xzf",
            tmp_archive.to_str().unwrap(),
            "-C",
            extract_dir.to_str().unwrap(),
            "toppar/top_all36_cgenff.rtf",
            "toppar/par_all36_cgenff.prm",
        ])
        .output();

    let mut found_rtf = extract_dir.join("toppar").join("top_all36_cgenff.rtf");
    let mut found_prm = extract_dir.join("toppar").join("par_all36_cgenff.prm");

    // Fallback: if archive layout differs, extract full and search
    if !tar_out.map(|o| o.status.success()).unwrap_or(false)
        || !found_rtf.exists()
        || !found_prm.exists()
    {
        let _ = Command::new("tar")
            .args([
                "-xzf",
                tmp_archive.to_str().unwrap(),
                "-C",
                extract_dir.to_str().unwrap(),
            ])
            .output();
        if let Some(p) = find_file_recursive(&extract_dir, "top_all36_cgenff.rtf") {
            found_rtf = p;
        }
        if let Some(p) = find_file_recursive(&extract_dir, "par_all36_cgenff.prm") {
            found_prm = p;
        }
    }

    if !found_rtf.exists() || !found_prm.exists() {
        let _ = fs::remove_file(&tmp_archive);
        let _ = fs::remove_dir_all(&extract_dir);
        return Err(TopparFetchError::FilesMissingInArchive);
    }

    let rtf_dest = dir.join("top_all36_cgenff.rtf");
    let prm_dest = dir.join("par_all36_cgenff.prm");
    fs::copy(&found_rtf, &rtf_dest)
        .map_err(|e| TopparFetchError::Io(rtf_dest.display().to_string(), e))?;
    fs::copy(&found_prm, &prm_dest)
        .map_err(|e| TopparFetchError::Io(prm_dest.display().to_string(), e))?;
    let _ = fs::write(dir.join("SOURCE.txt"), &chosen_label);

    let _ = fs::remove_file(&tmp_archive);
    let _ = fs::remove_dir_all(&extract_dir);

    Ok(CachedTopparPaths {
        label: chosen_label,
        cache_dir: dir,
        rtf_path: rtf_dest,
        prm_path: prm_dest,
    })
}

fn find_file_recursive(root: &Path, filename: &str) -> Option<PathBuf> {
    let entries = fs::read_dir(root).ok()?;
    for entry in entries.flatten() {
        let path = entry.path();
        if path.is_file() && path.file_name().and_then(|s| s.to_str()) == Some(filename) {
            return Some(path);
        }
        if path.is_dir() {
            if let Some(found) = find_file_recursive(&path, filename) {
                return Some(found);
            }
        }
    }
    None
}
