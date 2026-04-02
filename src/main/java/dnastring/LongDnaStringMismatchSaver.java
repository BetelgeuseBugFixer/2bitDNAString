package dnastring;

public class LongDnaStringMismatchSaver {

	long[] mismatches;
	int numberOfMismatches;

	int length;

	LongDnaStringMismatchSaver(long[] mismatches, int length) {
		this.mismatches = mismatches;
		this.length = length;
		this.numberOfMismatches = countMismatches(mismatches);
	}

	LongDnaStringMismatchSaver(long[] mismatches, int numberOfMismatches, int length) {
		this.mismatches = mismatches;
		this.numberOfMismatches = numberOfMismatches;
		this.length = length;
	}

	private static int countMismatches(long[] mismatchesInBits) {
		int numberOfMismachtches = 0;
		for (long mismatch : mismatchesInBits) {
			numberOfMismachtches += Long.bitCount(mismatch);
		}
		return numberOfMismachtches;
	}

	public int countMismatches() {
		return numberOfMismatches;
	}

	public int getLength() {
		return this.length;
	}
}
