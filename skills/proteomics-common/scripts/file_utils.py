#!/usr/bin/env python3
"""
File utility functions for flexible file naming in proteomics workflows.

This module provides functions to generate consistent, configurable file names
for proteomics analysis outputs, avoiding hardcoded file names.
"""

import datetime
import json
import os
import re
from typing import Any


class FileNaming:
    """
    Configurable file naming system for proteomics workflows.
    """

    # Default file name templates - now using placeholders for flexibility
    DEFAULT_TEMPLATES = {
        # Generic templates that can be used for any analysis type
        "data": "{basename}_{analysis_type}_data{ext}",
        "processed": "{basename}_{analysis_type}_processed{ext}",
        "results": "{basename}_{analysis_type}_results{ext}",
        "summary": "{basename}_{analysis_type}_summary.txt",
        "significant": "{basename}_{analysis_type}_significant{ext}",
        "matrix": "{basename}_{analysis_type}_matrix{ext}",
        "statistics": "{basename}_{analysis_type}_statistics{ext}",
        "enrichment": "{basename}_{analysis_type}_enrichment{ext}",
        # Visualization templates
        "plot": "{basename}_{analysis_type}_{plot_type}.png",
        "heatmap": "{basename}_{analysis_type}_heatmap.png",
        "clustermap": "{basename}_{analysis_type}_clustermap.png",
        "volcano": "{basename}_{analysis_type}_volcano.png",
        "dotplot": "{basename}_{analysis_type}_dotplot.png",
        # Metadata
        "metadata": "{basename}_{analysis_type}_metadata.json",
        "parameters": "{basename}_{analysis_type}_parameters.json",
        "dictionary": "{basename}_{analysis_type}_dictionary.json",
    }

    # Analysis type mappings for backward compatibility
    ANALYSIS_TYPE_MAPPINGS = {
        # Preprocessing
        "imputed": {"analysis_type": "imputed", "template_key": "processed"},
        "log2": {"analysis_type": "log2", "template_key": "processed"},
        "normalized": {"analysis_type": "normalized", "template_key": "processed"},
        # DEG analysis
        "deg_results": {"analysis_type": "deg", "template_key": "results"},
        "deg_summary": {"analysis_type": "deg", "template_key": "summary"},
        "significant_proteins": {"analysis_type": "deg", "template_key": "significant"},
        # Correlation analysis
        "correlation_matrix": {
            "analysis_type": "correlation",
            "template_key": "matrix",
        },
        "correlation_stats": {
            "analysis_type": "correlation",
            "template_key": "statistics",
        },
        "correlation_heatmap": {
            "analysis_type": "correlation",
            "template_key": "heatmap",
        },
        "correlation_clustermap": {
            "analysis_type": "correlation",
            "template_key": "clustermap",
        },
        # Statistical testing
        "statistical_test_results": {
            "analysis_type": "statistical_test",
            "template_key": "results",
        },
        "group_statistics": {
            "analysis_type": "statistical_test",
            "template_key": "statistics",
        },
        "testing_summary": {
            "analysis_type": "statistical_test",
            "template_key": "metadata",
        },
        "group_dictionary": {
            "analysis_type": "statistical_test",
            "template_key": "dictionary",
        },
        # Pathway enrichment
        "pathway_results": {"analysis_type": "pathway", "template_key": "enrichment"},
        "pathway_summary": {"analysis_type": "pathway", "template_key": "summary"},
        "enrichment_summary": {"analysis_type": "pathway", "template_key": "metadata"},
        "pathway_dot_plot": {"analysis_type": "pathway", "template_key": "dotplot"},
        "pathway_heatmap": {"analysis_type": "pathway", "template_key": "heatmap"},
        # Visualizations (legacy names)
        "volcano_plot": {"analysis_type": "deg", "template_key": "volcano"},
        "ma_plot": {"analysis_type": "deg", "template_key": "plot", "plot_type": "ma"},
        # Metadata (legacy names)
        "analysis_summary": {"analysis_type": "analysis", "template_key": "metadata"},
    }

    # Default file extensions for different output types
    DEFAULT_EXTENSIONS = {
        "data": ".csv",
        "results": ".csv",
        "summary": ".txt",
        "plot": ".png",
        "metadata": ".json",
    }

    def __init__(
        self,
        templates: dict[str, str] | None = None,
        extensions: dict[str, str] | None = None,
        use_basename: bool = True,
    ):
        """
        Initialize file naming system.

        Args:
            templates: Custom file name templates (overrides defaults)
            extensions: Custom file extensions (overrides defaults)
            use_basename: Whether to include input file basename in output names
        """
        self.templates = self.DEFAULT_TEMPLATES.copy()
        if templates:
            self.templates.update(templates)

        self.extensions = self.DEFAULT_EXTENSIONS.copy()
        if extensions:
            self.extensions.update(extensions)

        self.use_basename = use_basename

    def get_basename(self, input_path: str) -> str:
        """
        Extract basename from input file path.

        Args:
            input_path: Path to input file

        Returns:
            File basename without extension
        """
        return os.path.splitext(os.path.basename(input_path))[0]

    def generate_filename(
        self,
        template_key: str,
        input_path: str | None = None,
        output_dir: str | None = None,
        custom_ext: str | None = None,
        analysis_type: str | None = None,
        **kwargs,
    ) -> str:
        """
        Generate a file name using template.

        Args:
            template_key: Key for template in templates dictionary or legacy key
            input_path: Path to input file (for basename)
            output_dir: Output directory (optional)
            custom_ext: Custom file extension (overrides default)
            analysis_type: Type of analysis (e.g., 'deg', 'correlation', 'pathway')
            **kwargs: Additional template variables

        Returns:
            Generated file path
        """
        # Check if this is a legacy template key that needs mapping
        if template_key in self.ANALYSIS_TYPE_MAPPINGS:
            mapping = self.ANALYSIS_TYPE_MAPPINGS[template_key]
            # Use mapped template key
            mapped_key = mapping["template_key"]
            # Set analysis_type from mapping if not provided
            if analysis_type is None and "analysis_type" in mapping:
                analysis_type = mapping["analysis_type"]
            # Add any additional variables from mapping
            for key, value in mapping.items():
                if key not in ["template_key", "analysis_type"]:
                    kwargs[key] = value
            template_key = mapped_key

        if template_key not in self.templates:
            raise ValueError(f"Unknown template key: {template_key}")

        template = self.templates[template_key]

        # Prepare template variables
        variables = kwargs.copy()

        # Add analysis_type if provided
        if analysis_type:
            variables["analysis_type"] = analysis_type
        elif "analysis_type" not in variables:
            # Default analysis_type if not specified
            variables["analysis_type"] = "analysis"

        # Add basename if available and requested
        if input_path and self.use_basename:
            variables["basename"] = self.get_basename(input_path)
        else:
            variables["basename"] = ""

        # Determine file extension
        if custom_ext:
            variables["ext"] = custom_ext
        else:
            # Try to infer extension from template_key or analysis context
            if "plot" in template_key or template_key in [
                "volcano",
                "dotplot",
                "heatmap",
                "clustermap",
            ]:
                variables["ext"] = self.extensions["plot"]
            elif "summary" in template_key or template_key == "statistics":
                variables["ext"] = self.extensions["summary"]
            elif template_key in [
                "results",
                "matrix",
                "significant",
                "enrichment",
                "data",
                "processed",
            ]:
                variables["ext"] = self.extensions["results"]
            elif template_key in ["metadata", "parameters", "dictionary"]:
                variables["ext"] = self.extensions["metadata"]
            else:
                variables["ext"] = self.extensions["data"]

        # Apply template with all variables
        try:
            filename = template.format(**variables)
        except KeyError as e:
            missing_key = str(e).strip("'")
            raise ValueError(
                f"Missing template variable: {missing_key}. "
                f"Available variables: {list(variables.keys())}"
            )

        # Clean up filename (remove double underscores, etc.)
        filename = re.sub(r"_{2,}", "_", filename)
        filename = re.sub(r"^_|_$", "", filename)

        # Remove empty basename prefix if basename is empty
        if variables["basename"] == "":
            filename = re.sub(r"^_", "", filename)

        # Combine with output directory if provided
        if output_dir:
            os.makedirs(output_dir, exist_ok=True)
            return os.path.join(output_dir, filename)
        else:
            return filename

    def get_output_filenames(
        self,
        input_path: str,
        output_dir: str | None = None,
        analysis_type: str | None = None,
    ) -> dict[str, str]:
        """
        Get all relevant output file names for an analysis type.

        Args:
            input_path: Path to input file
            output_dir: Output directory (optional)
            analysis_type: Type of analysis ('zero_filling', 'log2', 'deg', etc.)

        Returns:
            Dictionary of output file names
        """
        filenames = {}

        if analysis_type == "zero_filling" or analysis_type == "imputation":
            filenames["imputed_data"] = self.generate_filename(
                "processed", input_path, output_dir, analysis_type="imputed"
            )

        elif analysis_type == "log2_transform" or analysis_type == "log2":
            filenames["log2_data"] = self.generate_filename(
                "processed", input_path, output_dir, analysis_type="log2"
            )

        elif analysis_type == "deg" or analysis_type == "differential_expression":
            filenames["results"] = self.generate_filename(
                "results", input_path, output_dir, analysis_type="deg"
            )
            filenames["summary"] = self.generate_filename(
                "summary", input_path, output_dir, analysis_type="deg"
            )
            filenames["significant"] = self.generate_filename(
                "significant", input_path, output_dir, analysis_type="deg"
            )
            filenames["volcano_plot"] = self.generate_filename(
                "volcano", input_path, output_dir, analysis_type="deg"
            )
            # Note: MA plot removed per user request

        elif analysis_type == "correlation":
            filenames["matrix"] = self.generate_filename(
                "matrix", input_path, output_dir, analysis_type="correlation"
            )
            filenames["stats"] = self.generate_filename(
                "statistics", input_path, output_dir, analysis_type="correlation"
            )
            filenames["heatmap"] = self.generate_filename(
                "heatmap", input_path, output_dir, analysis_type="correlation"
            )
            filenames["clustermap"] = self.generate_filename(
                "clustermap", input_path, output_dir, analysis_type="correlation"
            )

        elif analysis_type == "statistical_testing":
            filenames["results"] = self.generate_filename(
                "results", input_path, output_dir, analysis_type="statistical_test"
            )
            filenames["group_stats"] = self.generate_filename(
                "statistics", input_path, output_dir, analysis_type="statistical_test"
            )
            filenames["testing_summary"] = self.generate_filename(
                "metadata", input_path, output_dir, analysis_type="statistical_test"
            )
            filenames["group_dictionary"] = self.generate_filename(
                "dictionary", input_path, output_dir, analysis_type="statistical_test"
            )

        elif analysis_type == "pathway_enrichment":
            filenames["results"] = self.generate_filename(
                "enrichment", input_path, output_dir, analysis_type="pathway"
            )
            filenames["summary"] = self.generate_filename(
                "summary", input_path, output_dir, analysis_type="pathway"
            )
            filenames["enrichment_summary"] = self.generate_filename(
                "metadata", input_path, output_dir, analysis_type="pathway"
            )
            filenames["dot_plot"] = self.generate_filename(
                "dotplot", input_path, output_dir, analysis_type="pathway"
            )
            filenames["heatmap"] = self.generate_filename(
                "heatmap", input_path, output_dir, analysis_type="pathway"
            )

        else:
            # Return all possible filenames
            for key in self.templates:
                try:
                    filenames[key] = self.generate_filename(
                        key, input_path, output_dir, analysis_type=analysis_type
                    )
                except Exception:
                    pass

        return filenames


# Global instance for convenience
default_naming = FileNaming()


def get_output_filename(
    template_key: str,
    input_path: str | None = None,
    output_dir: str | None = None,
    **kwargs,
) -> str:
    """
    Convenience function to get output filename.

    Args:
        template_key: Template key
        input_path: Input file path
        output_dir: Output directory
        **kwargs: Additional template variables

    Returns:
        Generated file path
    """
    return default_naming.generate_filename(
        template_key, input_path, output_dir, **kwargs
    )


def get_analysis_filenames(
    input_path: str, output_dir: str | None = None, analysis_type: str | None = None
) -> dict[str, str]:
    """
    Convenience function to get analysis output filenames.

    Args:
        input_path: Input file path
        output_dir: Output directory
        analysis_type: Type of analysis

    Returns:
        Dictionary of output file names
    """
    return default_naming.get_output_filenames(input_path, output_dir, analysis_type)


def save_parameters(
    params: dict[str, Any],
    output_dir: str,
    input_basename: str | None = None,
    analysis_type: str | None = None,
) -> str:
    """
    Save analysis parameters to JSON file.

    Args:
        params: Parameters dictionary
        output_dir: Output directory
        input_basename: Input file basename (optional)
        analysis_type: Type of analysis (optional)

    Returns:
        Path to saved parameters file
    """
    # Add metadata
    params_with_meta = params.copy()
    params_with_meta["_metadata"] = {
        "generated": datetime.datetime.now().isoformat(),
        "input_file": input_basename if input_basename else "unknown",
        "tool": "proteomics-analysis",
        "version": "1.0.0",
    }

    # Generate filename using file naming system
    if input_basename:
        # Create a dummy input path for the file naming system
        dummy_input = (
            f"{input_basename}.csv"
            if not input_basename.endswith((".csv", ".tsv", ".txt"))
            else input_basename
        )
        filepath = get_output_filename(
            "parameters", dummy_input, output_dir, analysis_type=analysis_type
        )
    else:
        # Use generic name
        filepath = os.path.join(output_dir, "analysis_parameters.json")

    # Save to file
    with open(filepath, "w") as f:
        json.dump(params_with_meta, f, indent=2)

    return filepath


if __name__ == "__main__":
    # Test the file naming system
    test_input = "/path/to/proteomics_data.csv"

    print("Testing file naming system:")
    print(f"Input file: {test_input}")
    print(f"Basename: {default_naming.get_basename(test_input)}")
    print()

    # Test individual file names
    print("Generated file names:")
    print(f"Imputed data: {get_output_filename('imputed', test_input, '/output')}")
    print(f"Log2 data: {get_output_filename('log2', test_input, '/output')}")
    print(
        f"DEG results: {get_output_filename('deg_results', test_input, '/output/deg')}"
    )
    volcano = get_output_filename("volcano_plot", test_input, "/output/deg")
    print(f"Volcano plot: {volcano}")
    print()

    # Test analysis-specific file sets
    print("DEG analysis file set:")
    deg_files = get_analysis_filenames(test_input, "/output/deg", "deg")
    for key, path in deg_files.items():
        print(f"  {key}: {path}")
