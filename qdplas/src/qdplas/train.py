# Train RF classifier for plasmid vs chromosomal contigs

# Features: length, rel_length, gc_content, rel_gc_content, depth
# Output: classification (plasmid, yes or no)

import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import train_test_split
from sklearn.metrics import accuracy_score

def train_rf_classifier(input_file: str):
    # input file is a tsv where we extract the relevant features, namely:
    # length, relative_length, gc_content, relative_gc_content, depth, classification

    df = pd.read_csv(input_file, sep="\t")
    X = df[["length", "relative_length", "gc_content", "relative_gc_content", "depth"]]
    y = df["classification"]

    X_train, X_test, y_train, y_test = train_test_split(X, y, test_size=0.2, random_state=42)
    clf = RandomForestClassifier(n_estimators=100, random_state=42)
    clf.fit(X_train, y_train)
    y_pred = clf.predict(X_test)
    accuracy = accuracy_score(y_test, y_pred)
    print(f"Accuracy: {accuracy}")

    # also show the confusion matrix
    from sklearn.metrics import confusion_matrix
    cm = confusion_matrix(y_test, y_pred)
    print("Confusion Matrix:")
    print(cm)

    # export classifier for later use to a file
    import joblib
    joblib.dump(clf, "models/rf_classifier.pkl")

    return clf

def train_svm_classifier(input_file: str):
    # input file is a tsv where we extract the relevant features, namely:
    # length, relative_length, gc_content, relative_gc_content, depth, classification

    df = pd.read_csv(input_file, sep="\t")
    X = df[["length", "relative_length", "gc_content", "relative_gc_content", "depth"]]
    y = df["classification"]

    X_train, X_test, y_train, y_test = train_test_split(X, y, test_size=0.2, random_state=42)
    from sklearn.svm import SVC
    clf = SVC(kernel="linear", random_state=42)
    clf.fit(X_train, y_train)
    y_pred = clf.predict(X_test)
    accuracy = accuracy_score(y_test, y_pred)
    print(f"Accuracy: {accuracy}")
    
    # also show the confusion matrix
    from sklearn.metrics import confusion_matrix
    cm = confusion_matrix(y_test, y_pred)
    print("Confusion Matrix:")
    print(cm)

    # export classifier for later use to a file
    import joblib
    joblib.dump(clf, "models/svm_classifier.pkl")

    return clf

if __name__ == "__main__":
    import argparse
    parser = argparse.ArgumentParser(description="Train classifiers for plasmid vs chromosomal contigs")
    parser.add_argument("input_file", help="Input TSV file with contig features and classification")
    parser.add_argument("classifier", help="Classifier to train", choices=["rf", "svm"])
    args = parser.parse_args()

    if args.classifier == "rf":
        train_rf_classifier(args.input_file)
    elif args.classifier == "svm":
        train_svm_classifier(args.input_file)