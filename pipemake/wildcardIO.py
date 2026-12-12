import os
import re
import math
import logging

from collections import defaultdict
from snakemake.io import glob_wildcards

from pipemake.fileIO import FileIO


class WildcardIO:
    def __init__(self, wildcard_str, wildcard_dict, sample_keywords=[], **kwargs):
        # Confirm wildcards were assigned
        if not list(wildcard_dict):
            raise Exception(f"Unable to find wildcards within: {wildcard_str}")

        # Assign the basic arguments
        self.wildcard_str = wildcard_str
        self.wildcard_dict = wildcard_dict
        self.pipeline_arg = None

        # Check if the wildcard dict is empty
        missing_wildcards = [
            _w_name for _w_name, _w_value in self.wildcard_dict.items() if not _w_value
        ]
        if missing_wildcards:
            # Report that all wildcards are missing, likely due to incorrect filenames
            if len(missing_wildcards) == len(self.wildcard_dict):
                raise Exception(
                    "Unable to assign by wildcards. Please confirm the filenames are correct."
                )

            # Report the missing wildcards, not sure if this is possible
            else:
                raise Exception(
                    f"Unable to find wildcard values for: {', '.join(missing_wildcards)}"
                )

        if not sample_keywords:
            self.samples = {}
        else:
            self.samples = {_col: wildcard_dict[_col] for _col in sample_keywords}

    @classmethod
    def fromStr(cls, wildcard_str, **kwargs):
        
        # Wildcards are only supported in the filename, not the directory
        if "{" in os.path.dirname(wildcard_str):
            raise Exception(
                f"Wildcards are only supported in the filename, not the directory: {wildcard_str}"
            )

        # Wildcard constraints, such as {sample,[^_]+}, are not supported
        if re.search(r"\{\w+,", wildcard_str):
            raise Exception(f"Wildcard constraints are not supported: {wildcard_str}")

        # Create a dictionary to store the wildcard values
        wildcard_dict = defaultdict(list)

        # Use glob to retrieve wildcard entries
        wildcard_data = glob_wildcards(wildcard_str)

        # Loop the wildcard names - i.e. fields
        for wildcard_name in wildcard_data._fields:
            # Assign the wildcard values
            wildcard_values = list(dict.fromkeys(getattr(wildcard_data, wildcard_name)))

            # Loop the wildcard values
            for wildcard_value in wildcard_values:
                
                # Skip if the wildcard value is not a path
                if os.sep in wildcard_value:
                    # Assign the possible wildcard directory
                    wildcard_directory = os.path.join(
                        os.path.dirname(wildcard_str), os.path.dirname(wildcard_value)
                    )

                    # Check if the wildcard value contains a directory
                    if os.path.isdir(wildcard_directory):
                        logging.warning(
                            f"Wildcard ({wildcard_name}) value contains a directory: {os.path.dirname(wildcard_value)}. This is often caused by a subdirectory in the wildcard directory."
                        )
                        continue

                # Append the wildcard value to the wildcard dict
                wildcard_dict[wildcard_name].append(wildcard_value)

        return cls(wildcard_str, wildcard_dict, **kwargs)

    def standardizedFiles(self, standardized_wildcard, **kwargs):
        # Create list of the wildcard name and values
        wildcard_names = list(self.wildcard_dict)

        standardized_names = glob_wildcards(standardized_wildcard)._fields

        if set(wildcard_names) != set(standardized_names):
            raise Exception(
                f"Standardized wildcard ({standardized_wildcard}) does not match the sample wildcard ({self.wildcard_str}). Please confirm the same wildcards are used in both."
            )

        self.pipeline_arg = standardized_wildcard

        # The values the user listed for each wildcard, as strings.
        allowed_values = {
            name: {str(_v) for _v in values}
            for name, values in self.wildcard_dict.items()
        }

        # Track the total number of files that were found and standardized
        total_listed_files = 0

        # Find the existing files from the wildcard string
        found_files = glob_wildcards(self.wildcard_str)

        # Loop the found files and standardize them
        for values in zip(*found_files):

            # Create a dictionary of the wildcard names and values for the sample file
            sample_wildcard_dict = dict(zip(found_files._fields, values))           

            # Skip files whose wildcard values are not in the wildcard dict
            if any(
                value not in allowed_values[name]
                for name, value in sample_wildcard_dict.items()
            ):
                continue

            total_listed_files += 1

            sample_filename = self.wildcard_str.format(**sample_wildcard_dict)
            standardized_filename = standardized_wildcard.format(**sample_wildcard_dict)

            # Standardize the file
            sample_file = FileIO.create(sample_filename)
            sample_file.standardize(standardized_filename, **kwargs)

        # Report the combinations of listed values that have no file
        total_expected = math.prod(len(_values) for _values in allowed_values.values())
        total_missing_files = total_expected - total_listed_files
        if total_missing_files:
            logging.warning(
                f"Unable to find {total_missing_files} of {total_expected} files from the wildcard combinations. "
                "This may occur if wildcards are not always combined."
            )

    def returnPaths(self, copy_method="symbolic_link", **kwargs):
        if copy_method == "copy":
            return []
        elif copy_method == "symbolic_link":
            path_name = os.path.dirname(self.wildcard_str)
            if not os.path.isdir(path_name):
                raise Exception(f"Unable to assign path: {path_name}")
            return [os.path.abspath(path_name)]
        else:
            raise Exception(f"Unsupported copy method: {copy_method}")

    def returnSamples(self):
        return self.samples
