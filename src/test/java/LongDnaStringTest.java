import dnastring.LongDnaString;
import org.junit.Test;

import java.util.Random;

import static org.junit.Assert.assertEquals;

public class LongDnaStringTest {

	// Helper method to generate predictable random DNA strings
	private String generateRandomSequence(int length, long seed) {
		Random random = new Random(seed);
		char[] bases = {'A', 'C', 'T', 'G'};
		StringBuilder sb = new StringBuilder(length);
		for (int i = 0; i < length; i++) {
			sb.append(bases[random.nextInt(4)]);
		}
		return sb.toString();
	}

	@Test
	public void testMultiLongInitializationAndToString() {
		// Length 75 crosses the 32 and 64 boundaries (requires 3 longs)
		String sequence = generateRandomSequence(75, 42);
		LongDnaString dna = new LongDnaString(sequence);

		assertEquals(75, dna.getLength());
		assertEquals(sequence, dna.toString());
	}

	@Test
	public void testMultiLongSubstringAcrossBoundaries() {
		String sequence = generateRandomSequence(100, 42);
		LongDnaString dna = new LongDnaString(sequence);

		// Extract substring from index 30 to 70 (spans across all 3 longs)
		LongDnaString sub = dna.getSubstring(30, 70);

		assertEquals(sequence.substring(30, 70), sub.toString());
	}

	@Test
	public void testMultiLongAddition() {
		String seq1 = generateRandomSequence(40, 42);
		String seq2 = generateRandomSequence(50, 42);

		LongDnaString dna1 = new LongDnaString(seq1);
		LongDnaString dna2 = new LongDnaString(seq2);
		LongDnaString combined = dna1.add(dna2);

		assertEquals(90, combined.getLength());
		assertEquals(seq1 + seq2, combined.toString());
	}

	@Test
	public void testMultiLongMismatches() {
		// Two highly randomized sequences to ensure differences across multiple longs
		String seq1 = generateRandomSequence(80, 42);
		String seq2 = generateRandomSequence(80, 42);

		LongDnaString dna1 = new LongDnaString(seq1);
		LongDnaString dna2 = new LongDnaString(seq2);

		// Calculate expected mismatches manually using standard strings
		int expectedMismatches = 0;
		for (int i = 0; i < 80; i++) {
			if (seq1.charAt(i) != seq2.charAt(i)) {
				expectedMismatches++;
			}
		}

		assertEquals(expectedMismatches, LongDnaString.countMismatches(dna1, dna2));
	}
}