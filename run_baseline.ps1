# Commands to reproduce the HyperGen baseline
# Ensure HyperGen is installed via: cargo install --path .

echo "Running Sketching Baseline..."
hyper-gen sketch -p ./data_dummy/ref -o ./ref.sketch

echo "Running Distance Calculation..."
hyper-gen dist -r ./ref.sketch -q ./query.sketch -o ./output.ani -a 0