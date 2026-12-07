# Outreach draft, ready to copy and send. Do NOT send it without boss approval.

Subject: A triage ranker for your antibody designs, with an honest benchmark

Dear Dr Aridni Shah and Trisha Chatterjee,

I am Akshay Kammar, a BCA student at NHCE in Bengaluru, and I built a small tool for your work.

It is an Antibody Triage Ranker. It takes heavy and light chain sequences and ranks designs by developability, with a clear flag for each risk. It does not predict binding.

The honest benchmark: the total score is near random, AUC 0.522. One axis is real. DeepSP SAP_pos_CDR predicts HIC on both public sets, AUC 0.706 and 0.745, and it ships as a HIC risk axis only.

My ask is one test. Please run it blind on 100 of your past designs, with lab outcomes you already know, and tell me what it got wrong. The feedback command reports, flag by flag, which ones were right:

python3 -m src.cli feedback past_designs.csv -o results/feedback.json --format json

If the flags are wrong on your data, drop the tool. I will report the result plainly either way.

Thank you for reading this.

Akshay Kammar
