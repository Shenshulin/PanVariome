## =============================================================================
##  make_models.R -- 从真实参考 FASTA 经 MAFFT + hmmbuild 生成测试用 HMM 模型
##
##  用法（在 PanVariome 项目根目录）：
##    Rscript tests/fixtures/hmmer/make_models.R
##
##  产物：tests/fixtures/hmmer/modelA.hmm / modelB.hmm
##  这些是**真实构建**的 HMMER3/f profile HMM，不是手写 mock。
##  MAFFT / hmmbuild 全部经阶段 D 的 pv_run_external() 调用。
##  序列由 _pvtest/make_e_fixtures.py（seed=20261107）确定性生成。
## =============================================================================

args <- commandArgs(trailingOnly = FALSE)
fa <- sub("^--file=", "", args[grep("^--file=", args)])
here <- if (length(fa)) normalizePath(dirname(fa[1]), winslash = "/") else
  normalizePath("tests/fixtures/hmmer", winslash = "/")
root <- here
for (i in seq_len(8L)) {
  if (file.exists(file.path(root, "global.R")) && dir.exists(file.path(root, "R"))) break
  p <- dirname(root); if (identical(p, root)) break; root <- p
}
setwd(root)
source("R/external_tools.R", encoding = "UTF-8")
source("R/hmmer_family.R", encoding = "UTF-8")

fx <- file.path(root, "tests/fixtures/hmmer")
wd <- pv_get_task_tmpdir("fixture_model_build")
for (f in list.files(wd, all.files = TRUE, no.. = TRUE))
  unlink(file.path(wd, f), recursive = TRUE)

build_one <- function(ref, out_name, model_name) {
  ref_pure <- "ref.faa"
  file.copy(file.path(fx, ref), file.path(wd, ref_pure), overwrite = TRUE)
  v <- pv_validate_fasta(file.path(wd, ref_pure), min_seqs = 2L)
  if (!isTRUE(v$ok)) stop("参考 FASTA 无效：", paste(v$errors, collapse = "; "))

  a <- pv_run_external("mafft", c("--auto", "--quiet", ref_pure), wd = wd,
                       task_id = "fixture_model_build",
                       out_file = "ref.aln.faa", timeout = 300)
  if (!isTRUE(a$ok)) stop("MAFFT 失败：", a$message)

  s <- hf_fasta_to_stockholm(file.path(wd, "ref.aln.faa"),
                             file.path(wd, "ref.sto"))
  if (!isTRUE(s$ok)) stop("Stockholm 转换失败：", paste(s$errors, collapse = "; "))

  b <- pv_run_external("hmmbuild",
                       c("--amino", "-n", model_name, "model.hmm", "ref.sto"),
                       wd = wd, task_id = "fixture_model_build",
                       out_file = "model.hmm", timeout = 180)
  if (!isTRUE(b$ok)) stop("hmmbuild 失败：", b$message)

  vh <- hf_validate_hmm(file.path(wd, "model.hmm"))
  if (!isTRUE(vh$ok)) stop("生成的 HMM 无效：", paste(vh$errors, collapse = "; "))
  file.copy(file.path(wd, "model.hmm"), file.path(fx, out_name), overwrite = TRUE)
  cat(sprintf("BUILT %-16s NAME=%-16s LENG=%d NSEQ=%s\n",
              out_name, vh$models$name[1L], vh$models$length[1L],
              paste(vh$models$nseq[1L], collapse = "")))
  invisible(out_name)
}

build_one("ref_familyA.faa", "modelA.hmm", "FamilyA")
build_one("ref_familyB.faa", "modelB.hmm", "FamilyB")
cat("FIXTURE_MODELS_DONE\n")
