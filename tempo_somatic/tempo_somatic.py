import os

from voyager_sdk.operator.operator import Operator
from voyager_sdk.file_repository import FileRepository
from voyager_sdk.protocols.processors.file_processor import FileProcessor

TEMPO_FILE_GROUP = "1eb93702-1396-4950-89cd-4d6b63a17377"
TEMPO_PAIRING_FILE = "/data1/core006/ccs_pipelines/tempo/voyager/sample_pairing.txt"
TEMPO_OUTPUT_DIRECTORY = "/data1/core006/tempo-somatic-test/v2"

class TempoSomatic(Operator):
    """Base operator class for the SDK"""

    def __init__(
            self,
            request_id=None,
            run_ids=[],
            pipeline=None,
            pairing=None,
            output_directory_prefix=None,
            file_group=None,
            job_group_id=None,
            job_group_notifier_id=None,
            **kwargs):
        """
        request_id: metadata key:igoRequestId
        run_ids: ids of previous runs
        pipeline: {
            "pipeline_format": "",
            "pipeline_link": "",
            "pipeline_version: "",
            "pipeline_entrypoint": ""
        },
        file_group: file_group_id
        """
        self.tempo_file_group = TEMPO_FILE_GROUP
        self.pairing_file_location = TEMPO_PAIRING_FILE
        super().__init__(
            request_id=request_id,
            run_ids=run_ids or [],
            pipeline=pipeline,
            pairing=pairing,
            output_directory_prefix=output_directory_prefix,
            file_group=file_group,
            job_group_id=job_group_id,
            job_group_notifier_id=job_group_notifier_id,
            **kwargs)
        
    def get_jobs(self):
        """
        :return:  A list of dicts where each dict contains
            :app: dict in pipeline format
            :inputs: dict of inputs for the pipeline run
            :name: run name (Example: TumorSampleName Run 1)
        """
        jobs = []
        for run in self.get_runs():
            cmo_sample_name = run.tags["cmoSampleName"]
            tumor_or_normal = run.tags["tumorOrNormal"]
            target = run.tags["target"]
            bam = next(FileRepository.filter(metadata=f"cmoSampleName:{cmo_sample_name}", file_type="bam", file_group=self.tempo_file_group), None)
            bai = next(FileRepository.filter(metadata=f"cmoSampleName:{cmo_sample_name}", file_type="bai", file_group=self.tempo_file_group), None)
            if bam and bai:
                if tumor_or_normal == "Tumor":
                    # Find paired normal
                    normal = self.find_normal(cmo_sample_name)
                    if normal:
                        normal_bam = next(FileRepository.filter(metadata=f"cmoSampleName:{normal}", file_type="bam",
                                                                file_group=self.tempo_file_group), None)
                        normal_bai = next(FileRepository.filter(metadata=f"cmoSampleName:{normal}", file_type="bai",
                                                                file_group=self.tempo_file_group), None)
                        job = self.create_job(target, cmo_sample_name, bam, bai, normal, normal_bam, normal_bai)
                        jobs.append(job)
                else:
                    # Find paired tumors
                    tumors = self.find_tumors(cmo_sample_name)
                    for tumor in tumors:
                        tumor_bam = next(FileRepository.filter(metadata=f"cmoSampleName:{tumor}", file_type="bam",
                                                          file_group=self.tempo_file_group), None)
                        tumor_bai = next(FileRepository.filter(metadata=f"cmoSampleName:{tumor}", file_type="bai",
                                                          file_group=self.tempo_file_group), None)
                        job = self.create_job(target, tumor, tumor_bam, tumor_bai, cmo_sample_name, bam, bai)
                        jobs.append(job)
        return self.get_tempo_jobs(jobs)


    def _get_pairs_from_file(self):
        """
        Parse the pairing file (header: NORMAL_ID TUMOR_ID, whitespace separated).
        :return: list of unique (normal, tumor) tuples, in file order
        """
        pairs = []
        seen = set()
        with open(self.pairing_file_location) as f:
            header = f.readline().split()
            if [h.upper() for h in header] != ["NORMAL_ID", "TUMOR_ID"]:
                raise ValueError(f"Unexpected pairing file header: {header}")
            for line in f:
                cols = line.split()
                if not cols:
                    continue
                if len(cols) != 2:
                    raise ValueError(f"Malformed pairing line: {line!r}")
                pair = (cols[0], cols[1])
                if pair not in seen:
                    seen.add(pair)
                    pairs.append(pair)
        return pairs

    def find_normal(self, tumor):
        """
        :return: the normal sample paired with the tumor, or None if not paired
        """
        for normal, t in self._get_pairs_from_file():
            if t == tumor:
                return normal
        return None

    def find_tumors(self, normal):
        """
        :return: list of tumor samples paired with the normal (empty if none)
        """
        return [t for n, t in self._get_pairs_from_file() if n == normal]

    def get_tempo_jobs(self, tempo_inputs):
        tempo_jobs = list()
        for i, job in enumerate(tempo_inputs):
            tumor_sample_name = job["pairing"][0]["tumor_id"]
            normal_sample_name = job["pairing"][0]["normal_id"]

            name = "Tempo Somatic (%s, %s) " % (normal_sample_name, tumor_sample_name)

            tags = {
                "sampleNameTumor": tumor_sample_name,
                "sampleNameNormal": normal_sample_name
            }
            # pipeline = self.get_pipeline_id()
            log_prefix = f"{tumor_sample_name}_{normal_sample_name}"
            # log_directory = self.get_log_directory()
            #if self.output_directory_prefix:
            #    tags["output_directory_prefix"] = self.output_directory_prefix
            tempo_jobs.append(
                dict(
                    app=self._pipeline["pipeline_id"],
                    inputs=job,
                    name=name,
                    tags=tags,
                    output_directory=TEMPO_OUTPUT_DIRECTORY,
                    log_prefix=log_prefix,
                )
            )
        unique_jobs = []
        for single_job in tempo_jobs:
            if single_job not in unique_jobs:
                unique_jobs.append(single_job)
        return unique_jobs

    def create_job(self, target, tumor, tumor_bam, tumor_bai, normal, normal_bam, normal_bai):
        inputs = {
            "somatic": True,
            "aggregate": False,
            "assayType": "exome",
            "genome": None,
            "workflows": "snv,sv,mutsig,lohhla,facets,qc,msisensor",
            "anonymizeFQ": True,
            "bamMapping": [
                {
                    "sample": tumor,
                    "target": target,
                    "bam": {
                        "class": "File",
                        "location": f"iris://{tumor_bam.path}"
                    },
                    "bai": {
                        "class": "File",
                        "location": f"iris://{tumor_bai.path}"
                    }
                },
                {
                    "sample": normal,
                    "target": target,
                    "bam": {
                        "class": "File",
                        "location": f"iris://{normal_bam.path}"
                    },
                    "bai": {
                        "class": "File",
                        "location": f"iris://{normal_bai.path}"
                    }
                }
            ],
            "pairing": [
                {
                    "tumor_id": tumor,
                    "normal_id": normal
                }
            ]
        }
        return inputs
