
# Module 10 – Medical Imaging AI: Build It, Then Break It

**Course:** BIOT 6900 – AI-Powered Biotech Workflows  
**Assignment:** Computational Lab 10  
**Student:** Ajay Kanaparthy  
**University:** Northeastern University

## Overview

This assignment investigates whether high accuracy makes a medical imaging AI model trustworthy.

I fine-tuned a pretrained DenseNet121 model using PathMNIST colorectal tissue images to classify normal and tumour tissue. I then introduced my own barcode-style scanner artifact to investigate whether the model would learn an artificial shortcut instead of biological tissue features.

## Files

- **[BIOT6900_Module10_Assignment.ipynb](BIOT6900_Module10_Assignment.ipynb)** – Completed Jupyter notebook containing model training, Grad-CAM, occlusion analysis, confounder injection, reliance tests, and clean-control comparisons.
- **[BIOT6900_Module10_Report_ScannerTag.pdf](BIOT6900_Module10_Report_ScannerTag.pdf)** – Final report discussing experimental results, model limitations, and clinical deployment considerations.

## Methods

- PathMNIST colorectal histopathology dataset
- Transfer learning using DenseNet121
- Grad-CAM and occlusion sensitivity
- Barcode-style scanner confounder
- Tumour recall and prediction flip-rate testing
- Clean-model control comparison

## Key Results

| Metric | Result |
|---|---|
| Clean model test accuracy | 93.3% |
| Confounded model validation accuracy | 100% |
| Confounded tumour recall with barcode | 99.3% |
| Confounded tumour recall without barcode | 35.0% |
| Confounded model prediction flip rate | 91.0% |
| Clean model prediction flip rate | 6.7% |
| Occlusion evidence on barcode | 71.6% |

## Conclusion

The experiment demonstrated that a medical imaging model can achieve excellent validation accuracy while relying heavily on an artificial feature.

The scanner-tag model learned the barcode as a shortcut, while the clean model was much less affected by it.

These findings highlight the importance of explainability, independent validation, and robustness testing before medical AI models can be trusted in clinical settings.

## Tools

Python, PyTorch, MONAI, MedMNIST, NumPy, Matplotlib, and Scikit-learn.

The notebook can run on a CPU using the `biot6900` environment. It uses a prepared PathMNIST subset when available and otherwise downloads the original dataset.

