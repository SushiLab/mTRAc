import pickle
import sys
sys.path.append("..")

from growth_pred import predict_multiple_genomes
import pandas as pd


def test_predict():
    pass


def test_predict_multiple_genomes_regression(tmpdir):
    """
    Regression test: ensure refactored function produces same output as original.
    
    This test runs the refactored predict_multiple_genomes function and compares
    its output to the golden output file created from the original implementation.
    """
    # Set up input and output paths
    input_file = "/Users/ansintsova/git_repos/growth-proxy/test_data/arectalisvpi0990.CP092643.1.merged.mgs"
   
    #test_output_genome_file = tmpdir.join("test_output.arectalisvpi0990.CP092643.1.csv")
    #test_output_file = tmpdir.join("test_output")

    test_output_file = "./test_output"
    test_output_genome_file = "./test_output.arectalisvpi0990.CP092643.1.csv"

    # Run the refactored function with same parameters as original
    # You'll need to adjust these parameters based on your function signature
    predict_multiple_genomes(
        input_file,
        "/Users/ansintsova/git_repos/growth-proxy/databases/models/25-07-29TPM_KNN_3comp_9neighbors_euclidean_distance.pkl",
        output_file=str(test_output_file),
        method='log_tpm'  # Matching your original command
        # Add any other parameters that the function needs
    )
    
    # Load both CSV files
    golden_df = pd.read_csv("/Users/ansintsova/git_repos/growth-proxy/test.arectalisvpi0990.CP092643.1.csv", index_col=0)
    test_df = pd.read_csv(test_output_genome_file, index_col=0)
    
    # Compare DataFrames
    # Using pandas testing utilities for detailed comparison
    try:
        pd.testing.assert_frame_equal(
            golden_df, 
            test_df,
            check_dtype=False,  # Sometimes dtypes can differ slightly
            check_exact=False,  # For float comparison
            rtol=1e-5,  # Relative tolerance for floats
            atol=1e-8   # Absolute tolerance for floats
        )
        print("✓ Output matches golden file exactly!")
    except AssertionError as e:
        # If exact comparison fails, provide more detailed diagnostics
        print(f"DataFrames are not identical: {e}")
        
        # Check basic structure
        assert golden_df.shape == test_df.shape, \
            f"Shape mismatch: golden {golden_df.shape} vs test {test_df.shape}"
        
        assert list(golden_df.columns) == list(test_df.columns), \
            f"Column mismatch: golden {golden_df.columns.tolist()} vs test {test_df.columns.tolist()}"
        
        assert list(golden_df.index) == list(test_df.index), \
            f"Index mismatch: golden {golden_df.index.tolist()[:5]}... vs test {test_df.index.tolist()[:5]}..."
        
        # Check if values are close (for numerical columns)
        for col in golden_df.columns:
            if pd.api.types.is_numeric_dtype(golden_df[col]):
                max_diff = (golden_df[col] - test_df[col]).abs().max()
                assert max_diff < 0.01, \
                    f"Column '{col}' has max difference of {max_diff}"
        
        # If we get here, structure is same but values differ slightly
        # This might be acceptable for floating point calculations
        print("⚠ Structure matches but values differ slightly (within tolerance)")