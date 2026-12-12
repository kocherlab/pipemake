#!/usr/bin/env python

import os
import logging
import shutil
from time import strftime

from pipemake import __version__
from pipemake.logger import startEarlyLogger, startLogger, logArgDict
from pipemake.parser import PipelineParser
from pipemake.snakemakeIO import SnakePipelineIO
from pipemake.pipelineIO import ConfigPipelinesIO
from pipemake.workflowIO import confirmSafeToOverwrite, collectExistingPaths


def main():
    # Log in the console format until the log file exists
    startEarlyLogger()

    # Assign the pipeline directory
    if os.environ.get("PM_SNAKEMAKE_DIR"):
        pipeline_storage_dir = os.environ.get("PM_SNAKEMAKE_DIR")
    else:
        pipeline_storage_dir = "pipelines"

    # Confirm the pipeline directory exists
    if not os.path.isdir(pipeline_storage_dir):
        raise Exception(f"Unable to find pipeline directory: {pipeline_storage_dir}")

    # Load the pipeline configs
    pipeline_configs = ConfigPipelinesIO.fromDirectory(pipeline_storage_dir)

    # Parse the aguments from the configs
    pipeline_parser = PipelineParser.create(pipeline_configs)
    pipeline_args = pipeline_parser.returnArgs()

    # Assign the pipeline directory to an environment variable, if found
    if os.environ.get("PM_SINGULARITY_DIR") and not pipeline_args["singularity_dir"]:
        pipeline_args["singularity_dir"] = os.environ.get("PM_SINGULARITY_DIR")

    # Update the pipeline args with the pipeline directory
    pipeline_args["pipeline_storage_dir"] = pipeline_storage_dir

    # Check that a pipeline was assigned
    if not pipeline_args["pipeline"]:
        raise Exception("No pipeline specified")

    # Assign the pipeline job directory
    pipeline_args["pipeline_job_dir"] = "pipemake"

    # Create a variable for renaming the previous workflow directory if it exists
    previous_workflow_dir = None

    # Check for a previous workflow directory
    if os.path.exists(pipeline_args["workflow_dir"]):
        # Never delete the directory unless explicitly requested
        if not pipeline_args["overwrite"]:
            raise Exception(
                f"Workflow directory already exists: {pipeline_args['workflow_dir']}. "
                "Please choose a new --workflow-dir, or use --overwrite to permanently "
                "delete the existing directory and everything in it."
            )

        # Confirm the directory is safe to delete
        confirmSafeToOverwrite(
            pipeline_args["workflow_dir"],
            input_paths=collectExistingPaths(pipeline_args, omit=["workflow_dir"]),
            job_dir=pipeline_args["pipeline_job_dir"],
        )

        # Update the previous workflow directory variable, with a timestamp to avoid overwriting any previous directories
        previous_workflow_dir = f"{pipeline_args['workflow_dir'].rstrip(os.sep)}_previous.{strftime('%Y%m%d_%H%M%S')}"

        # Rename the previous workflow directory to the new name with a timestamp
        os.rename(pipeline_args["workflow_dir"], previous_workflow_dir)

    # Build the workflow
    try:
        _buildWorkflow(pipeline_args, pipeline_configs)
    
    # if it fails, rename the previous workflow directory back to the original name
    except BaseException:
        if previous_workflow_dir:

            # Assign the failed log file path
            failed_log = os.path.join(pipeline_args["workflow_dir"], pipeline_args["pipeline_job_dir"], "pipeline.log")
            failed_log_copy = f"{pipeline_args['workflow_dir'].rstrip(os.sep)}.failed.{strftime('%Y%m%d_%H%M%S')}.log"

            # If the failed log file exists, copy to the workflow directory with a timestamp to avoid overwriting any previous failed logs
            if os.path.isfile(failed_log):
                try:
                    logging.warning(f"Workflow failed. Copying failed log to: {failed_log_copy}")
                    shutil.copy(failed_log, failed_log_copy)
                except OSError:
                    logging.warning(f"Unable to keep the failed log: {failed_log}")

            shutil.rmtree(pipeline_args["workflow_dir"], ignore_errors=True)
            os.rename(previous_workflow_dir, pipeline_args["workflow_dir"])
        raise
    
    # If the workflow was built successfully, delete the previous workflow directory
    else:
        if previous_workflow_dir:
            shutil.rmtree(previous_workflow_dir)

def _buildWorkflow(pipeline_args, pipeline_configs):

    # Create the pipeline job directory
    if not os.path.exists(
        os.path.join(pipeline_args["workflow_dir"], pipeline_args["pipeline_job_dir"])
    ):
        os.makedirs(
            os.path.join(
                pipeline_args["workflow_dir"], pipeline_args["pipeline_job_dir"]
            )
        )

    # Start logger and log the arguments
    startLogger(
        os.path.join(
            pipeline_args["workflow_dir"],
            pipeline_args["pipeline_job_dir"],
            "pipeline.log",
        )
    )
    logging.info(f"pipemake version: {__version__}")
    logArgDict(pipeline_args, omit=["pipeline_job_dir"])

    # Log any warnings from loading the pipeline configs
    for load_warning in pipeline_configs.load_warnings:
        logging.warning(load_warning)

    # Assign the pipeline config
    pipeline_config = pipeline_configs[pipeline_args["pipeline"]]

    # Process the pipeline setup
    pipeline_config.setupPipeline(pipeline_args)

    # Add the samples to the pipeline args
    pipeline_args.update(pipeline_config.samples)

    # Add the setup pipeline args to the pipeline args
    pipeline_args.update(pipeline_config.setup_pipeline_args)

    # Create the snakemake pipeline
    snakemake_pipeline = SnakePipelineIO.open(**pipeline_args)

    # Add the snakemake modules to the pipeline
    for smkm_filename in pipeline_config.snakefiles:
        snakemake_pipeline.addModule(smkm_filename)

    # Add the snakemake links to the pipeline
    for smkm_links in pipeline_config.snakelinks:
        snakemake_pipeline.addSnakeLink(smkm_links)

    # Build the singularity containers
    snakemake_pipeline.buildSingularityContainers()

    # Create the snakemake config file
    snakemake_pipeline.writeConfig(pipeline_args)

    # Create the snakemake piepline file
    snakemake_pipeline.writePipeline()

    # Close the snakemake pipeline
    snakemake_pipeline.close()

    # Print the singularity help message
    pipeline_config.helpMessage(pipeline_args)


if __name__ == "__main__":
    main()
