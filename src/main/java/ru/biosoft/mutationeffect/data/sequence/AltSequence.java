package ru.biosoft.mutationeffect.data.sequence;

import ru.biosoft.mutationeffect.Variant;

public class AltSequence implements Sequence {
	
	private Sequence refSeq;
	private Variant var;
	
	public AltSequence(Sequence refSeq, Variant var)
	{
		this.refSeq = refSeq;
		this.var = var;
	}

	@Override
	public String name() {
		return refSeq.name();
	}

	@Override
	public int length() {
		return refSeq.length() + var.alt.length()-var.ref.length();
	}

	@Override
	public byte get(int pos) {
		checkBounds(pos);
		if(var.isInsertion())
		{
			if(pos <= var.pos)
				return refSeq.get(pos);
			if(pos <= var.pos + var.alt.length())
				return (byte)var.alt.charAt(pos-var.pos-1);
			return refSeq.get(pos - var.alt.length());
		}else
		{
			if(pos < var.pos)
				return refSeq.get(pos);
			if(pos < var.pos + var.alt.length())
				return (byte)var.alt.charAt(pos-var.pos);
			return refSeq.get(pos - var.alt.length()+ var.ref.length());
		}
	}

}
