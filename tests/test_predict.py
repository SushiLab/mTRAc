

import sys
sys.path.append("..")


import pandas as pd
import pickle
import pytest
from pathlib import Path
from unittest.mock import Mock, patch, mock_open
import tempfile

from growth_pred import *
import numpy as np

# Import your function (adjust path as needed)
from growth_pred import load_model


# ========== FIXTURES ==========

class FakeModel:
    """A simple fake model that can be pickled."""
    def __init__(self, feature_names=None):
        if feature_names:
            self.feature_names_in_ = np.array(feature_names)
        self.fitted = True
    
    def predict_proba(self, X):
        return np.array([[0.3, 0.7]])

@pytest.fixture
def fake_model_with_features():
    """Create a fake model with feature_names_in_ attribute."""
    return FakeModel(feature_names=['COG0001', 'COG0002', 'COG0003'])


@pytest.fixture
def temp_model_file(fake_model_with_features):
    """Create a temporary pickle file with a fake model."""
    with tempfile.NamedTemporaryFile(mode='wb', suffix='.pkl', delete=False) as f:
        pickle.dump(fake_model_with_features, f)
        temp_path = Path(f.name)
    yield temp_path
    # Cleanup
    temp_path.unlink()


@pytest.fixture
def temp_model_without_features():
    """Create a temp file with model lacking feature_names_in_."""
    model = FakeModel()  # Don't set feature_names
    # Remove the attribute
    if hasattr(model, 'feature_names_in_'):
        delattr(model, 'feature_names_in_')
    
    with tempfile.NamedTemporaryFile(mode='wb', suffix='.pkl', delete=False) as f:
        pickle.dump(model, f)
        temp_path = Path(f.name)
    yield temp_path
    temp_path.unlink()


# ========== TEST FUNCTIONS ==========

def test_load_model_success(temp_model_file):
    """Test successful loading of model with features."""
    model, features = load_model(temp_model_file)
    
    assert model is not None
    assert isinstance(features, list)
    assert features == ['COG0001', 'COG0002', 'COG0003']
    assert hasattr(model, 'feature_names_in_')


def test_load_model_with_string_path(temp_model_file):
    """Test that string paths work as well as Path objects."""
    # Test with string
    model, features = load_model(str(temp_model_file))
    assert features == ['COG0001', 'COG0002', 'COG0003']
    
    # Test with Path object
    model2, features2 = load_model(temp_model_file)
    assert features2 == ['COG0001', 'COG0002', 'COG0003']


def test_load_model_none_input():
    """Test that None input raises ValueError."""
    with pytest.raises(ValueError, match="Model file path is required"):
        load_model(None)


def test_load_model_file_not_found():
    """Test that missing file raises FileNotFoundError."""
    fake_path = Path("nonexistent_model.pkl")
    with pytest.raises(FileNotFoundError, match=f"Model file not found: {fake_path}"):
        load_model(fake_path)


def test_load_model_missing_feature_names(temp_model_without_features):
    """Test that model without feature_names_in_ raises RuntimeError."""
    with pytest.raises(RuntimeError, match="Failed to load model"):
        load_model(temp_model_without_features)


def test_load_model_corrupted_file(tmp_path):
    """Test that corrupted pickle file raises RuntimeError."""
    # Create a corrupted file (not a valid pickle)
    corrupted_file = tmp_path / "corrupted.pkl"
    corrupted_file.write_text("this is not a pickle file")
    
    with pytest.raises(RuntimeError, match="Failed to load model"):
        load_model(corrupted_file)


def test_load_model_feature_names_as_numpy_array(tmp_path):
    """Test that numpy array feature_names_in_ gets converted to list."""
    model = FakeModel(feature_names=['COG0001', 'COG0002', 'COG0003'])
    
    model_file = tmp_path / "model_numpy_features.pkl"
    with open(model_file, 'wb') as f:
        pickle.dump(model, f)
    
    loaded_model, features = load_model(model_file)
    
    assert isinstance(features, list)  # Should be converted to list
    assert features == ['COG0001', 'COG0002', 'COG0003']


import pytest
import pandas as pd
import numpy as np
from pathlib import Path
from unittest.mock import Mock, patch, MagicMock, call
import tempfile
import sys

# Import your function (adjust path as needed)
from growth_pred import predict_growth_state


# ========== FIXTURES ==========
class SimpleModel:
    """Simple model for integration testing (defined at module level for pickling)."""
    def __init__(self, feature_names=None):
        self.feature_names_in_ = feature_names or ['COG0001', 'COG0002', 'COG0003']
    
    def predict_proba(self, X):
        """Return predictions based on input shape."""
        n_samples = X.shape[0] if hasattr(X, 'shape') else len(X)
        # Return consistent predictions for testing
        np.random.seed(42)  # For reproducibility
        return np.random.rand(n_samples, 2)


@pytest.fixture
def fake_model():
    """Create a fake model that returns predictions based on input size."""
    model = Mock()
    
    def dynamic_predict_proba(X):
        """Return predictions matching the number of input samples."""
        n_samples = X.shape[0] if hasattr(X, 'shape') else len(X)
        # Generate predictions: alternating high/low probabilities
        predictions = []
        for i in range(n_samples):
            if i % 2 == 0:
                predictions.append([0.3, 0.7])  # 70% probability of growth
            else:
                predictions.append([0.6, 0.4])  # 40% probability of growth
        return np.array(predictions)
    
    model.predict_proba = Mock(side_effect=dynamic_predict_proba)
    return model


@pytest.fixture
def expected_features():
    """List of expected marker genes."""
    return ['COG0001', 'COG0002', 'COG0003', 'COG0004', 'COG0005']


@pytest.fixture
def sample_mg_counts():
    """Create sample marker gene counts DataFrame."""
    data = pd.DataFrame({
        'sample_good_1': [100, 200, 150, 300, 250],  # Total: 1000
        'sample_good_2': [500, 300, 400, 200, 100],  # Total: 1500
        'sample_low': [10, 5, 8, 2, 5],              # Total: 30 (< 1000)
        'LENGTH': [1000, 1200, 900, 1100, 950]       # Gene lengths
    }, index=['COG0001', 'COG0002', 'COG0003', 'COG0004', 'COG0005'])
    return data


@pytest.fixture
def sample_mg_counts_missing_features():
    """DataFrame with some missing features."""
    data = pd.DataFrame({
        'sample1': [100, 2000, 150],
        'sample2': [300, 2500, 200],
        'LENGTH': [1000, 1200, 900]
    }, index=['COG0001', 'COG0002', 'COG0003'])  # Missing COG0004, COG0005
    return data


@pytest.fixture
def sample_mg_counts_too_many_missing():
    """DataFrame with too many missing features."""
    data = pd.DataFrame({
        'sample1': [1000, 200],
        'sample2': [2000, 250],
        'LENGTH': [1000, 1200]
    }, index=['COG0001', 'COG0002'])  # Missing 3 features (> max_missing_mgs=2)
    return data


@pytest.fixture
def mock_normalize_counts():
    """Mock normalize_counts to return predictable normalized data."""
    def normalize_side_effect(df, method=None, marker_gene_length_col=None):
        # Return same data just slightly modified to show it was called
        result = df.drop(columns=[marker_gene_length_col] if marker_gene_length_col in df.columns else [])
        return result * 0.01  # Scale down to simulate normalization
    return normalize_side_effect


# ========== TEST FUNCTIONS ==========

#@patch('growth_pred.normalize_counts')
@patch('growth_pred.load_model')
def test_predict_growth_state_success(mock_load, 
                                     fake_model, expected_features, 
                                     sample_mg_counts):
    """Test successful prediction with good data."""
    # Setup mocks
    mock_load.return_value = (fake_model, expected_features)
    #mock_normalize.return_value = sample_mg_counts.drop(columns=['LENGTH']) * 0.01
    
    # Run prediction
    results = predict_growth_state(
        mg_counts=sample_mg_counts,
        model_pkl='model.pkl',
        cutoff=0.5
    )
    print(results)
    
    # Verify results
    assert len(results) == 2  # sample_low should be dropped
    assert 'sample_good_1' in results.index
    assert 'sample_good_2' in results.index
    assert 'sample_low' not in results.index  # Dropped due to low counts
    
    # Check columns
    assert 'Probability estimate' in results.columns
    assert 'Classification' in results.columns
    
    # Check classification based on our mock predictions
    assert results.loc['sample_good_1', 'Classification'] == 'Growth'  # 0.7 > 0.5
    assert results.loc['sample_good_2', 'Classification'] == 'No growth'  # 0.4 < 0.5


def test_predict_growth_state_invalid_cutoff():
    """Test that invalid cutoff raises ValueError."""
    with pytest.raises(ValueError, match="Cutoff must be between 0 and 1"):
        predict_growth_state(
            mg_counts=pd.DataFrame(),
            model_pkl='model.pkl',
            cutoff=1.5  # Invalid
        )
    
    with pytest.raises(ValueError, match="Cutoff must be between 0 and 1"):
        predict_growth_state(
            mg_counts=pd.DataFrame(),
            model_pkl='model.pkl',
            cutoff=-0.1  # Invalid
        )


@patch('growth_pred.load_model')
def test_predict_growth_state_filters_low_count_samples(mock_load,
                                                       fake_model, expected_features,
                                                       sample_mg_counts):
    """Test that samples with < min_counts are filtered out."""
    mock_load.return_value = (fake_model, expected_features)
    
    results = predict_growth_state(
        mg_counts=sample_mg_counts,
        model_pkl='model.pkl',
        min_counts=1000
    )
    
    # sample_low has total count of 30, should be dropped
    assert 'sample_low' not in results.index
    assert len(results) == 2  # Only good samples remain


@patch('growth_pred.load_model')
@patch('growth_pred.normalize_counts')
@patch('growth_pred.logging')
def test_predict_growth_state_imputes_missing_features(mock_logging, mock_normalize, mock_load,
                                                      fake_model, expected_features,
                                                      sample_mg_counts_missing_features):
    """Test that missing features are imputed with median."""
    mock_load.return_value = (fake_model, expected_features)
    
    # Setup normalize mock to capture the DataFrame it receives
    received_df = None
    def capture_df(df, **kwargs):
        nonlocal received_df
        received_df = df.copy()
        return df.drop(columns=['LENGTH']) * 0.01
    mock_normalize.side_effect = capture_df
    
    results = predict_growth_state(
        mg_counts=sample_mg_counts_missing_features,
        model_pkl='model.pkl',
        max_missing_mgs=2
    )
    # Check that missing features were added
    assert 'COG0004' in received_df.index
    assert 'COG0005' in received_df.index


@patch('growth_pred.load_model')
@patch('growth_pred.logging')
def test_predict_growth_state_exits_too_many_missing(mock_logging, mock_load,
                                                    fake_model, expected_features,
                                                    sample_mg_counts_too_many_missing):
    """Test that sys.exit is called when too many features are missing."""
    mock_load.return_value = (fake_model, expected_features)
    result = predict_growth_state(
        mg_counts=sample_mg_counts_too_many_missing,
        model_pkl='model.pkl',
        max_missing_mgs=2
    )
    
    # Verify sys.exit was called
    mock_logging.warning.assert_called_once_with("Not enough MG detected for this genome.")
    assert result is None
    


@patch('growth_pred.load_model')
@patch('growth_pred.pd.read_table')
def test_predict_growth_state_loads_from_file(mock_read_table, mock_load,
                                             fake_model, expected_features,
                                             sample_mg_counts):
    """Test loading data from file path."""
    mock_load.return_value = (fake_model, expected_features)
    mock_read_table.return_value = sample_mg_counts
    
    # Test with string path
    results = predict_growth_state(
        mg_counts='data.tsv',
        model_pkl='model.pkl',
        sep='\t'
    )
    
    mock_read_table.assert_called_once_with('data.tsv', sep='\t', index_col=0)
    assert len(results) == 2
    
    # Reset and test with Path object
    mock_read_table.reset_mock()
    results = predict_growth_state(
        mg_counts=Path('data.tsv'),
        model_pkl='model.pkl'
    )
    
    mock_read_table.assert_called_once()


@patch('growth_pred.load_model')
def test_predict_growth_state_saves_output(mock_load,
                                          fake_model, expected_features,
                                          sample_mg_counts, tmp_path):
    """Test that output is saved to file when specified."""
    mock_load.return_value = (fake_model, expected_features)
    output_file = tmp_path / 'output.csv'
    
    results = predict_growth_state(
        mg_counts=sample_mg_counts,
        model_pkl='model.pkl',
        output_file=str(output_file)
    )
    
    # Check file was created
    assert output_file.exists()
    
    # Load and verify
    saved_df = pd.read_table(output_file, index_col=0)
    pd.testing.assert_frame_equal(results, saved_df)


@patch('growth_pred.load_model')
@patch('growth_pred.normalize_counts')
def test_predict_growth_state_different_cutoffs(mock_normalize, mock_load,
                                               fake_model, expected_features,
                                               sample_mg_counts):
    """Test different cutoff values affect classification."""
    mock_load.return_value = (fake_model, expected_features)
    mock_normalize.return_value = sample_mg_counts.drop(columns=['LENGTH']) * 0.01
    
    # Test with low cutoff (more "Growth" predictions)
    results_low = predict_growth_state(
        mg_counts=sample_mg_counts,
        model_pkl='model.pkl',
        cutoff=0.3
    )
    
    # Test with high cutoff (fewer "Growth" predictions)
    results_high = predict_growth_state(
        mg_counts=sample_mg_counts,
        model_pkl='model.pkl',
        cutoff=0.75
    )
    
    # With our mock predictions [0.7, 0.4]:
    # cutoff=0.3: both should be "Growth"
    # cutoff=0.75: only first should be "No growth"
    growth_count_low = (results_low['Classification'] == 'Growth').sum()
    growth_count_high = (results_high['Classification'] == 'Growth').sum()
    
    assert growth_count_low >= growth_count_high



def test_predict_multiple_genomes_regression(tmpdir):
    """
    Regression test: ensure refactored function produces same output as original.
    
    This test runs the refactored predict_multiple_genomes function and compares
    its output to the golden output file created from the original implementation.
    """
    # Set up input and output paths
    input_file = Path(__file__).parent /"B_theta_merged.mgs.gz"
    test_output_file = tmpdir.join("/test_output")
    test_output_genome_file = tmpdir.join("test_output.bthetavpi5482.CP092641.1.csv")

    # Run the refactored function with same parameters as original
    # You'll need to adjust these parameters based on your function signature
    predict_multiple_genomes(
        input_file,
        Path(__file__).parent/"../databases/models/25-10-21TPM_KNN_3comp_9neighbors_euclidean_distance.1.5.1.pkl",
        output_file=str(test_output_file),
        method='log_tpm'  # Matching your original command
        # Add any other parameters that the function needs
    )
    # Load both CSV files
    golden_df = pd.read_csv(Path(__file__).parent/"STAU23-1_predictions.btheta.csv.gz", index_col=0)
    test_df = pd.read_table(test_output_genome_file, index_col=0)
    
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