# processed_train_data.h5

## Description

`processed_train_data.h5` contains DAS measurements for individual train passages.

Each train passage is represented by:

- a DAS signal (`sig`)
- train metadata
- DAS acquisition metadata
- train-signature metadata derived from the signal

The file is stored in HDF5 format and can be accessed from both Python and MATLAB, see [Reading the file](#reading-the-file)

---

## Data specification

### Dataset organization

Each train is stored as a separate HDF5 dataset.

Example:

```text
processed_train_data.h5
├── 20260914_12345
├── 20260914_67890
├── 20260915_54321
└── ...
```

Dataset names are unique train identifiers generated as:

```text
YYYYMMDD_TRAINID
```

Example:

```text
20260914_12345
```

If multiple train passages receive the same identifier, a numeric suffix is added:

```text
20260914_12345_1
20260914_12345_2
```

A list of train identifiers currently in the file is presented at the end of the document, see [Train keys](#train-keys)


### Signal (`sig`)

The dataset itself contains the processed DAS signal.

Type:

```text
2-dimensional array
```

Shape:

```text
(n_samples, n_channels)
```

where:

- rows correspond to time samples
- columns correspond to DAS channels

During dataset generation, the original DAS files were read using: 

```python
load_multiple_DAS_files(...)
```

with

```python
integrate=False
unwr=True
metaDetail=1
```


### Metadata

Metadata are stored as HDF5 attributes attached to each train dataset.

Typical contents:

```text
das
train
rmp
channel_range
```

Some metadata fields are stored as JSON objects and automatically reconstructed when loaded using the provided `read_h5()` function.

---

## Metadata fields

### train

Information describing the train passage.

Example:

```text
{
    "id": 41901,
    "date": "2026-08-25T12:34:56",
    "direction": "Northbound",
    "alarm": false,
    "speed_mps": 27.8
}
```

### Fields

| Field | Description |
|---------|---------|
| id | Train identifier |
| date | Train timestamp (UTC) |
| direction | Train direction |
| alarm | Alarm flag |
| speed_mps | Estimated train speed (m/s) |


### channel_range

First and last DAS channel included in the analysis.

Example:

```text
[3000, 5200]
```

### das

Metadata returned by:

```python
load_multiple_DAS_files(...)
```

The exact contents depend on the DAS source data and reader version but typically contain information such as:

```text
header
appended
```

The `header` section includes for example:

```text
dt
dx
```

where:

| Field | Meaning |
|---------|---------|
| dt | Original DAS sampling interval (s) |
| dx | Channel spacing (m) |

Example:

```python
meta["das"]["header"]["dt"]
meta["das"]["header"]["dx"]
```


### rmp

Data associated with the RMS train signature derived from the signal.

Example:

```text
{    
    "values": [...],
    "dt": 0.1,
    "front": [...],
    "rear": [...],
    "slope": ...
}
```

where

| Field | Meaning |
|-------|---------|
| values | RMS values of the DAS signal for each time window and channel |
| dt | Sampling interval of the RMS train signature (s) |
| front | Estimated trajectory of the front of the train across channels |
| rear | Estimated trajectory of the rear of the train across channels |
| slope | Slope of the fitted train ridge, used to estimate train speed |

---

## Reading the file

### Python

List available trains

```python
import h5py

with h5py.File("processed_train_data.h5", "r") as f:
    print(list(f.keys()))
```

Read one train

```python
import json
import h5py

key = "20260825_41912"
with h5py.File("processed_train_data.h5", "r") as f:    
    ds = f[key]
    
    meta = dict(ds.attrs)
    for attr in list(meta):
        if meta.pop(f"{attr}__is_json", False):
            meta[attr] = json.loads(meta[attr])
    
    sig = ds[...]
    
```

Alternatively, use the [Python implementation of `read_h5`](#read_h5py):

```python
meta, sig = read_h5("processed_train_data.h5", key="20260825_41912")
```


Access train metadata

```python
train_meta = meta["train"]

train_id = train_meta["id"]
direction = train_meta["direction"]
speed_mps = train_meta["speed_mps"]
```

Access DAS metadata

```python
dt = meta["das"]["header"]["dt"]
dx = meta["das"]["header"]["dx"]
```

Access RMS data

```python
rms_data = meta["rmp"]

rms_values = rms_data["values"]
dt_rms = rms_data["dt"]

```

### Find train passages by direction

Each key identifies one train passage. This example collects the keys for northbound trains. It reads only the `train` metadata, so the signals stay on disk.

```python
import json
import h5py

target_direction = "North"

with h5py.File("processed_train_data.h5", "r") as f:
    keys = []
    for key, ds in f.items():
        train = json.loads(ds.attrs["train"])
        if train.get("direction") == target_direction:
            keys.append(key)
```

#### Find train passages by meta data attributes

This example collects the keys for all train passages with direction `"North"`. It reads only the `train` metadata.

```python
target_direction = "North"
with h5py.File("processed_train_data.h5", "r") as f:
    keys = []
    for key, ds in f.items():
        train = json.loads(ds.attrs["train"])
        if train.get("direction") == target_direction:
            keys.append(key)
```

This example checks both the direction and the date. `startswith()` matches the date even when the timestamp also includes a time.

```python
target_direction = "North"
target_date = "2026-08-26"

with h5py.File("processed_train_data.h5", "r") as f:
    keys = []
    for key, ds in f.items():
        train = json.loads(ds.attrs["train"])
        if (
            train.get("direction") == target_direction
            and train.get("date", "").startswith(target_date)
        ):
            keys.append(key)
```

Use the `keys` list from either example to read the selected passages and store them in `data` under their corresponding keys.

```python
data = {}
for key in keys:
    meta, sig = read_h5("processed_train_data.h5", key)
    data[key] = {"meta": meta, "sig": sig}
```

For any selected key, `data[key]["sig"]` gives you the signal and `data[key]["meta"]` gives you the metadata.

This example uses the [`read_h5` function](#read_h5py) defined below.

---

### MATLAB

Read signal

```matlab
sig = h5read("processed_train_data.h5", "/20260825_41912").';
```
Transpose `.'` is used to return data in (n_samples, n_channels) because Matlab h5read returns (n_channels, n_samples). 


Attributes of the metadata can be inspected using:

```matlab
info = h5info("processed_train_data.h5", "/20260825_41912");
attrs = info.Attributes;
```

JSON-formatted attributes such as `das`, `train`, and `rmp` can be decoded using, for example:

```matlab
train = jsondecode(h5readatt("processed_train_data.h5", "/20260825_41912", "train"));
```

Reading all meta data could look like:

```matlab
info = h5info("processed_train_data.h5", "/20260825_41912");
attrs = info.Attributes;

names = string({attrs.Name});
meta = struct();

for k = 1:numel(attrs)
    name = names(k);
    if endsWith(name, "__is_json")
        continue
    end

    value = attrs(k).Value;
    flagIdx = find(names == name + "__is_json", 1);
    if ~isempty(flagIdx) && attrs(flagIdx).Value
        value = jsondecode(value);
    end

    meta.(name) = value;
end
```

To read both the metadata and the signal, use the [MATLAB implementation of `read_h5`](#read_h5m):

```matlab
[meta, sig] = read_h5("processed_train_data.h5", "20260825_41912");
```
---

## read_h5.py

```python
import h5py
import json
from pathlib import Path

def read_h5(filename, key):    
    filepath = Path(filename)
    
    if not filepath.is_file():
        raise FileNotFoundError(f"No regular file at path: {filepath}")
        
    with h5py.File(filepath, "r") as f:                       
        
        if key not in f:
            available = ", ".join(sorted(f.keys())) or "(none)"
            raise KeyError(
                f"Key {key!r} not found in {str(filename)!r}. "
                f"Available keys: {available}"
            )
                
        ds = f[key]

        m = dict(ds.attrs)
        for attr in list(m):
            if m.pop(f"{attr}__is_json", False):
                m[attr] = json.loads(m[attr])

        arr = ds[...]
              
    return m, arr

```

### read_h5.m

```matlab
function [meta, arr] = read_h5(filename, key)
    filename = string(filename);
    key = strip(string(key), "left", "/");

    if ~isfile(filename)
        error("read_h5:FileNotFound", ...
            "No regular file at path: %s", filename);
    end

    info = h5info(filename, "/");
    keys = string({info.Datasets.Name});

    if ~any(keys == key)
        available = "(none)";
        if ~isempty(keys)
            available = strjoin(sort(keys), ", ");
        end
        error("read_h5:KeyNotFound", ...
            "Key '%s' not found in '%s'. Available keys: %s", ...
            key, filename, available);
    end

    dataset = "/" + key;
    ds = h5info(filename, dataset);
    names = string({ds.Attributes.Name});
    meta = struct();

    for name = names
        if endsWith(name, "__is_json")
            continue
        end

        value = h5readatt(filename, dataset, name);
        flagName = name + "__is_json";

        if any(names == flagName)
            flag = h5readatt(filename, dataset, flagName);
            if any(strcmpi(string(flag), ["true", "1"]))
                value = jsondecode(value);
            end
        end

        meta.(name) = value;
    end
    
    % Here transpose .' is used to make it (n_samples, n_channels)
    arr = h5read(filename, dataset).';

end
```

---

## Train keys
Currently (2026-12-07) the file contains data collected at Vassijaure with the following train keys:

- 20260825_41901
- 20260825_41902
- 20260825_41911
- 20260825_41912
- 20260825_42602
- 20260825_42603
- 20260825_42604
- 20260825_42605
- 20260825_49704
- 20260825_49705
- 20260825_49909
- 20260825_49911
- 20260825_49913
- 20260825_49914
- 20260825_49915
- 20260825_49917
- 20260825_49918
- 20260825_49920
- 20260825_49923
- 20260825_49924
- 20260825_49930
- 20260825_49932
- 20260825_49943
- 20260825_49962
- 20260826_41901
- 20260826_41902
- 20260826_41911
- 20260826_41912
- 20260826_42602
- 20260826_42603
- 20260826_42604
- 20260826_42605
- 20260826_49704
- 20260826_49909
- 20260826_49911
- 20260826_49912
- 20260826_49913
- 20260826_49914
- 20260826_49915
- 20260826_49916
- 20260826_49917
- 20260826_49918
- 20260826_49919
- 20260826_49920
- 20260826_49923
- 20260826_49924
- 20260826_49930
- 20260826_49931
- 20260826_49932
- 20260826_49943
- 20260826_49962
- 20260827_42602
- 20260827_42604
- 20260827_49705
- 20260827_49909
- 20260827_49912
- 20260827_49930
- 20260827_49931
- 20260827_49932
- 20260825_41901_1
