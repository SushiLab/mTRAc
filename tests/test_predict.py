import pickle

# Load the pickle file
with open('/science/ansintsova/growth-proxy/databases/models/25-07-29MG_KNN_3comp_9neighbors_euclidean_distance.pkl', 'rb') as f:
    model = pickle.load(f)

if isinstance(model, tuple):
    print(f"Tuple length: {len(model)}")
    for i, item in enumerate(model):
        print(f"Item {i}: type={type(item)}")
        if hasattr(item, 'shape'):
            print(f"  Shape: {item.shape}")
        if isinstance(item, list):
            print(f"  List length: {len(item)}")
            print(f"  First few items: {item[:5]}")
