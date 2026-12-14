"""Build the RN19010 test project (seed) from the 272B house Obio template.
Only driver plumbing is changed (paths, renv, external clarity DB chunk);
module code that calls biologicSeqTools2 is left untouched."""
import os, re, shutil, sys
WS = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else os.getcwd()
TPL = "/nemo/stp/babs/working/boeings/Projects/bonfantip/ellie.phylactopoulos/272B_PBL_EP_RNASeq_high_low_oxygen_RN18119huoec/scripts/RN18119huoec"
RN = "/nemo/stp/babs/working/boeings/Projects/pachnisv/yuuki.obata/694_bulkRNAseq_enteric_neurons_wt_vs_ahr_ko_RN19010"
SEED = f"{WS}/bst_work/seed/proj"
RUN = f"{WS}/bst_work/run/proj/"          # fixed absolute path used by every run
if os.path.exists(SEED): shutil.rmtree(SEED)
SW = f"{SEED}/scripts/bulkRNAseq_workflow"
os.makedirs(f"{SEED}/data"); os.makedirs(f"{SEED}/workdir")
shutil.copytree(f"{TPL}/src", f"{SW}/src")
os.makedirs(f"{SW}/design")
for f in ["design.table.txt", "model.table.txt"]:
    shutil.copy(f"{RN}/scripts/AHR/design/{f}", f"{SW}/design/{f}")
for f in ["rsem.count.txt", "dfTPM.txt"]:          # house format: gene_id + sample columns, LF line ends
    rows = open(f"{RN}/data/{f}", "rb").read().replace(b"\r\n", b"\n").decode().rstrip("\n").split("\n")
    hdr = rows[0].split("\t"); drop = hdr.index("gene_name")
    open(f"{SEED}/data/{f}", "w").write("\n".join("\t".join(c for k, c in enumerate(r.split("\t")) if k != drop) for r in rows) + "\n")

def rd(f): return open(f"{TPL}/{f}", encoding="utf-8", errors="replace").read().replace("\r\n", "\n")
RENV = re.compile(r'if \(!file\.exists\("renv\.lock"\)\)\{.*?\n\}\n', re.S)
REPORT = re.compile(r'```\{r create_report_params.*?\n```\n', re.S)
STUB = '```{r create_report_params, eval=T, results="asis"}\nprojectParams <- list(title = "bst equivalence run RN19010", subtitle = "test", abstract = "test")\n```\n'

a = rd("PartA_Automatic_Setup.Rmd")
a = RENV.sub("", a, count=1)
a = re.sub(r'projectDir <- gsub\([^\n]*\n', f'projectDir <- "{RUN}"\n', a, count=1)
a = re.sub(r'workdir <- gsub\([^\n]*\n', f'workdir <- "{RUN}workdir/"\n', a, count=1)
call = f'''pipelineList <- biologicSeqTools2::assembleBiologicProject(
  designFN =  paste0(projectDir, "scripts/bulkRNAseq_workflow/design/design.table.txt"),
  modelFN =  paste0(projectDir, "scripts/bulkRNAseq_workflow/design/model.table.txt"),
  countTableFN = paste0(projectDir, "data/rsem.count.txt"),
  TpmTableFN =   paste0(projectDir, "data/dfTPM.txt"),
  biologicSettingsFN = paste0(projectDir, "scripts/bulkRNAseq_workflow/design/biologic.settings.file.csv"),
  PcaFN =  NULL,
  calculate_DGE = TRUE,
  calculate_LRT = TRUE,
  DEseq2External_DGE = NULL,
  DEseq2External_LRT = NULL,
  projectFolder = projectDir,
  experiment_id = "bstopt19010",
  project_name = "bst equivalence test",
  lims.id = "bstopt19010",
  labname = "Pachnis",
  NtopGenes = 500,
  experiment.type = "bulk_rna_seq",
  species = "mus_musculus",
  release = "release-89",
  count.table.headline = "TPM-values for all Samples",
  count.table.sidelabel = "TPM",
  heatmap.headline.text = "Heatmap: Row-averaged Expr",
  designTScol = NULL,
  timecourse.units = NULL,
  primDataDB = "test_data",
  db.user = "babs",
  host = "clvd1-db-u-p-31.thecrick.org",
  lab.categories.table = "bstopt_lab_categories"
)
'''
a, k = re.subn(r'pipelineList <- biologicSeqTools2::assembleBiologicProject\(.*?\n\)\n', lambda m: call, a, count=1, flags=re.S)
assert k == 1, "assemble call not found"
a = a.replace("child = '../../src/modules/", "child = 'src/modules/")
a, k = REPORT.subn(STUB, a, count=1); assert k == 1
open(f"{SW}/PartA_Automatic_Setup.Rmd", "w").write(a)

b = rd("PartB_Analysis.Rmd")
b = RENV.sub("", b, count=1)
b = re.sub(r'workdir <- gsub\([^\n]*\n', f'workdir <- "{RUN}workdir/"\n', b, count=1)
b, k = REPORT.subn(STUB, b, count=1); assert k == 1
open(f"{SW}/PartB_Analysis.Rmd", "w").write(b)
print("seed written:", SEED)
for x in ["renv::", "clarity_shadow", "../../src"]:
    print(x, x in a, x in b)
