package ru.biosoft.mutationeffect.data.sequence;

import ru.biosoft.mutationeffect.data.Fasta;

public class RCSequence implements Sequence {

	private Sequence seq;
	public RCSequence(Sequence seq)
	{
		this.seq = seq;
	}
	
	@Override
	public String name() {
		return seq.name();
	}

	@Override
	public int length() {
		return seq.length();
	}

	@Override
	public byte get(int pos) {
		checkBounds(pos);
		return Fasta.comp(seq.get(seq.length() - pos - 1));
	}
	
	@Override
	public boolean isRevComp() {
		return !seq.isRevComp();
	}

}
